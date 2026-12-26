# Using Integrate inside an optimizer

An optimizer, a root finder or a simulation may evaluate the same kind of integral thousands to
millions of times, for parameters you do not control. This chapter covers what matters in that
setting: computing the nodes once, keeping the objective smooth, and handling invalid parameters.

## Compute the nodes once

`legendre_rule` and the other rule functions compute their nodes on every call. The types in
`integrate::rules` compute them once:

```rust,editable
use integrate::rules::GaussLegendre;

let rule = GaussLegendre::<f64>::new(20).unwrap();

// I(θ) = ∫₀¹ e^(θx) dx
let objective = |theta: f64| rule.integrate(|x| (theta * x).exp(), 0.0, 1.0);

println!("I(0.5) = {:.12}", objective(0.5));
println!("I(2.0) = {:.12}", objective(2.0));
```

| Type | Integral |
|---|---|
| `GaussLegendre` | \\(\int\_a^b f(x)\\,dx\\) |
| `GaussKronrod` | \\(\int\_a^b f(x)\\,dx\\), with an error estimate |
| `GaussHermite` | \\(\int\_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx\\) |
| `GaussLaguerre` | \\(\int\_0^{\infty} f(x)\\,e^{-x}\\,dx\\) |
| `GaussChebyshev1` | \\(\int\_{-1}^{1} f(x) / \sqrt{1-x^2}\\,dx\\) |
| `GaussChebyshev2` | \\(\int\_{-1}^{1} f(x) \sqrt{1-x^2}\\,dx\\) |

The gain depends on the rule. With a cheap integrand and 20 points, a `GaussHermite` object is
over 100 times faster than `gauss_hermite_rule`, and a `GaussLegendre` object about 8 times
faster than `legendre_rule`, whose nodes come from tables.

If the integrand can process a whole slice at once, for example with SIMD, use
`integrate_batch`. It works in a buffer that you pass in, so repeated calls do not allocate.

## Use fixed rules with gradient-based optimizers

A rule object evaluates the integrand at the same points of the interval every time. If
\\(f(t, \theta)\\) is smooth in \\(\theta\\), the computed objective
\\(\theta \mapsto \int f(t, \theta)\\,dt\\) is smooth too.

An adaptive method such as `adaptive_simpson_method` chooses its points depending on the
integrand. When \\(\theta\\) changes slightly, the points can change, and the result jumps by an
amount related to the tolerance. The jumps are harmless for a single integral, but divided by a
small step they ruin a finite-difference derivative: it can even have the wrong sign.

| Optimizer | Fixed rules | Adaptive methods |
|---|---|---|
| Gradient-based | yes | no |
| Derivative-free | yes | yes, with a tolerance well below the differences that matter |

### Integrands with a kink

Costs such as \\(\int |e(t, \theta)|\\,dt\\) have a kink wherever the error \\(e\\) crosses zero.
Two things follow:

- the computed objective has a kink in \\(\theta\\) each time a crossing passes a node;
- Gauss rules converge slowly, because they rely on the integrand being smooth.

For gradient-based optimizers, prefer a squared error (ISE or ITSE), or replace \\(|e|\\) with
\\(\sqrt{e^2 + \varepsilon^2}\\) for a small \\(\varepsilon\\).

## Check for NaN

An optimizer will try parameters that make no sense. Rule objects check the number of points
once, in `new`. After that, integrating never panics unless the integrand does:

| Limits | Result |
|---|---|
| NaN or infinite | NaN |
| \\(a > b\\) | \\(-\int\_b^a f(x)\\,dx\\) |
| \\(a = b\\) | 0 |

The rule *functions*, such as `legendre_rule`, panic on NaN, infinite or reversed limits.

**Turn NaN into the worst possible value before comparing.** Rust's comparisons do not do it for
you: `f64::min` ignores NaN, and `f64::total_cmp` can sort it *below* every number, depending on
its sign.

```rust,editable
use integrate::rules::GaussLegendre;

let rule = GaussLegendre::<f64>::new(20).unwrap();

let cost = |b: f64| {
    let value = rule.integrate(|x| (x - 1.0).powi(2), 0.0, b);
    if value.is_nan() { f64::INFINITY } else { value }
};

println!("{}", cost(2.0));
println!("{}", cost(f64::NAN)); // inf
```

NaN can also come from the integrand. With `GaussLaguerre` and `GaussHermite`, the outermost
nodes lie far out, where the weights are tiny or even 0. If the integrand overflows to infinity
there, zero times infinity gives NaN. For example, \\(e^{x/2}\\) works with 200 Laguerre points
and gives NaN with 500. Use fewer points: 20 to 50 are enough for most smooth integrands.

## Compute the gradient in the same pass

For a smooth integrand and fixed limits, the gradient of the integral is the integral of the
gradient:

\\[
\nabla\_\theta \int\_a^b f(t, \theta)\\,dt = \int\_a^b \nabla\_\theta f(t, \theta)\\,dt.
\\]

`integrate_vec` computes several integrals on the same nodes, so the work they share is done
once. The integrand receives all the nodes and fills one row of values per node:

```rust,editable
use integrate::rules::GaussLegendre;

let rule = GaussLegendre::<f64>::new(20).unwrap();
let mut scratch = Vec::new(); // reused across calls
let mut out = [0.0; 3];

// I(p, q) = ∫₀² p e^(-qt) dt
let (p, q) = (3.0, 0.7);
rule.integrate_vec(
    |ts, values| {
        for (t, row) in ts.iter().zip(values.chunks_exact_mut(3)) {
            let e = (-q * t).exp();
            row[0] = p * e; // the integrand
            row[1] = e; // its derivative in p
            row[2] = -p * t * e; // its derivative in q
        }
    },
    0.0,
    2.0,
    &mut scratch,
    &mut out,
);
println!("value {:.6}, gradient ({:.6}, {:.6})", out[0], out[1], out[2]);
```

The same method computes several costs of one signal, such as IAE, ISE, ITAE and ITSE.

## Optimize an expected value

A robust objective averages the cost over a random disturbance. For a normal variable
\\(X \sim N(\mu, \sigma^2)\\), `GaussHermite::expect_normal` computes \\(E[f(X)]\\):

```rust,editable
use integrate::rules::GaussHermite;

let rule = GaussHermite::<f64>::new(10).unwrap();

let cost = |x: f64| x.powi(4) - 2.0 * x * x + 0.3 * x;
// E[cost(x + ξ)] with ξ ~ N(0, 0.2²)
let robust = |x: f64| rule.expect_normal(cost, x, 0.2);

println!("cost(-1) = {:.4}, robust cost(-1) = {:.4}", cost(-1.0), robust(-1.0));
```

The last argument is the standard deviation, not the variance. If it is 0, the result is
`f(mu)`; if it is negative, the result is NaN.

For several independent variables, nest the calls. With \\(n\\) points and \\(d\\) variables this
takes \\(n^d\\) evaluations, so it is practical only for a few variables. For more
variables with uniform distributions, see [Quasi-Monte Carlo](qmc.md).

## Integrate simulated data

When the integrand comes from a simulation, its values exist only at the time steps. The
functions in `integrate::sampled` integrate such samples. Here is the ITAE criterion
\\(\int t\\,|e(t)|\\,dt\\) of a simulated error:

```rust,editable
use integrate::sampled::trapezoid;

// Euler simulation of e' = -k e
let (k, dt) = (2.0, 0.001);
let mut e = 1.0_f64;
let mut t_abs_e = Vec::new();
for i in 0..=5000 {
    t_abs_e.push(i as f64 * dt * e.abs());
    e += dt * -k * e;
}
println!("ITAE = {:.4}", trapezoid(&t_abs_e, dt)); // about 1/k² = 0.25
```

`simpson` is more accurate if the samples are smooth and precise enough. For data with kinks or
noise, `trapezoid` is the safer choice. Use `trapezoid_xy` for uneven time steps, and
`cumulative_trapezoid` for a running integral.
