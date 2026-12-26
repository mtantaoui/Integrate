# Adaptive Gauss-Kronrod

*Available from version 0.6.*

## Motivation

`adaptive_gauss_kronrod` is the method to try first for a difficult integrand. It is a port of
QAGS and QAGI from [QUADPACK](https://www.netlib.org/quadpack/), the method behind SciPy's `quad`. It needs
few evaluations for a smooth integrand, and it can handle a singularity at a limit, such as
\\(\ln x\\) or \\(1/\sqrt x\\) at 0. The limits can be infinite.

## Example

```rust,editable
use integrate::adaptive_quadrature::{adaptive_gauss_kronrod, AdaptiveOptions, AdaptiveStatus};

// ∫₀¹ ln(x) dx = -1
let result = adaptive_gauss_kronrod(f64::ln, 0.0, 1.0, &AdaptiveOptions::default());

if result.status == AdaptiveStatus::Converged {
    println!("{:.12} ± {:.1e}", result.value, result.abs_err);
    println!("{} evaluations", result.n_evals);
} else {
    println!("not reliable: {:?}", result.status);
}
```

## Accuracy

Evaluations and error for integrals on \\([0, 1]\\), with a tolerance of \\(10^{-10}\\):

| Integrand | Adaptive Gauss-Kronrod | Adaptive Simpson | Gauss-Legendre |
|---|---|---|---|
| \\(e^x\\) | 21 evaluations, 2e-16 | 257 evaluations, 2e-12 | 21 points, 2e-16 |
| \\(\sqrt x\\) | 231 evaluations, 2e-16 | 1,629 evaluations, 4e-12 | 231 points, 8e-9 |
| \\(\ln x\\) | 231 evaluations, 1e-16 | fails | 231 points, 1e-5 |
| \\(1/\sqrt x\\) | 231 evaluations, 2e-15 | fails | 231 points, 4e-3 |

## Options

| Field | Default | Meaning |
|---|---|---|
| `abs_tol` | `1e-10` | absolute error to reach |
| `rel_tol` | `1e-10` | relative error to reach |
| `max_subdivisions` | 50 | largest number of subintervals |
| `rule` | `G10K21` | [Gauss-Kronrod rule](../gauss_quadrature/gauss_kronrod.md) on each subinterval |

The method stops when it meets either tolerance. For `f32` integrands, use tolerances of `1e-5` or
more. Set only the fields you need:

```rust,editable
use integrate::adaptive_quadrature::{adaptive_gauss_kronrod, AdaptiveOptions};

let options = AdaptiveOptions {
    max_subdivisions: 200,
    ..AdaptiveOptions::default()
};
let result = adaptive_gauss_kronrod(|x: f64| (1000.0 * x).sin(), 0.0, 1.0, &options);
println!("{:?}", result);
```

## Status

The function does not panic on bad input. Check `status` before using the value:

| Status | Meaning | `value` |
|---|---|---|
| `Converged` | the estimated error meets the tolerance | the integral |
| `MaxSubdivisions` | more subdivisions are needed | best estimate |
| `RoundOff` | round-off prevents a smaller error | best estimate |
| `Divergent` | the integral probably diverges, or converges too slowly | best estimate |
| `NonFinite` | the integrand returned NaN or infinity | NaN |
| `InvalidInput` | a limit is NaN, or an option is not valid | NaN |

## Infinite limits

```rust,editable
use integrate::adaptive_quadrature::{adaptive_gauss_kronrod, AdaptiveOptions};

// ∫ 1/(1+x²) dx over the whole line = π
let f = |x: f64| 1.0 / (1.0 + x * x);
let options = AdaptiveOptions::default();
let result = adaptive_gauss_kronrod(f, f64::NEG_INFINITY, f64::INFINITY, &options);
println!("{:.12}", result.value);
```

The interval is mapped to \\((0, 1]\\) with \\(x = a + (1-t)/t\\). On the whole line, the method
integrates \\(f(x) + f(-x)\\) from 0 to infinity.

**Shift and scale the variable if the function is not centered near 0, or is much wider or
narrower than 1.** Otherwise the result can be wrong without any warning. For
\\(e^{-(x-c)^2}\\) over the whole line:

| Center \\(c\\) | Result | Status |
|---|---|---|
| 0 | 1.7724538509, correct | `Converged` |
| 10 | 1.7724538509, correct | `Converged` |
| 100 | **0, wrong** | `Converged` |

At \\(c = 100\\), none of the points is close to the peak, so the function looks like 0. For a peak
of width \\(s\\) at \\(m\\), substitute \\(x = m + s u\\):

```rust,editable
use integrate::adaptive_quadrature::{adaptive_gauss_kronrod, AdaptiveOptions};

let f = |x: f64| (-(x - 100.0).powi(2)).exp();
let (m, s) = (100.0, 1.0);
let g = |u: f64| s * f(m + s * u);
let options = AdaptiveOptions::default();
let result = adaptive_gauss_kronrod(g, f64::NEG_INFINITY, f64::INFINITY, &options);
println!("{:.12}", result.value); // √π
```

Two more cautions:

- On the whole line, the odd part of the function cancels. A divergent integral such as
  \\(\int x\\,dx\\) gives 0.
- Functions that oscillate without decaying quickly, such as \\(\sin(x)/x\\), do not converge.

If the function contains the factor \\(e^{-x^2}\\) or \\(e^{-x}\\) and is smooth otherwise,
[Gauss-Hermite](../gauss_quadrature/gauss_hermite.md) or
[Gauss-Laguerre](../gauss_quadrature/gauss_laguerre.md) needs fewer evaluations.

## How it works

The interval with the largest error is split in two, again and again, and a Gauss-Kronrod rule is
applied to each part. Next to a singularity, the parts become smaller and smaller, and the
estimates approach the integral slowly but regularly. Wynn's epsilon algorithm uses this
regularity to predict their limit. This is why \\(\ln x\\) needs only a few subdivisions.

The integrand is never evaluated at the limits, except on an interval so short that no
floating-point number lies between them and a node.

## Limitations

- **Split the integral at singular points inside the interval.** Otherwise the method is slow or
  inaccurate. This also applies where the integrand is undefined: \\(\sin(x)/x\\) on
  \\([-1, 1]\\) gives `NonFinite`, because the first node is 0.
- **A singularity at a limit that is large compared with the length of the interval costs
  accuracy,** because \\(b - x\\) loses digits when \\(x\\) is close to \\(b\\). The relative error for
  \\(1/\sqrt{b-x}\\) is about 1e-13 on \\([0, 1]\\), but 1e-8 on \\([10^6, 10^6 + 1]\\). Use
  [tanh-sinh](tanh_sinh.md) with distances there.
- **The error is an estimate,** not a guarantee. A narrow peak between the nodes can be missed.
- **Do not use it inside a gradient-based optimizer.** The points depend on the integrand, so the
  result is not a smooth function of the parameters; see
  [Using Integrate inside an optimizer](../optimizer.md).

## References

\\[
[1]: \text{Piessens R., de Doncker-Kapenga E., Überhuber C. W., Kahaner D. K., }
\textit{QUADPACK: A Subroutine Package for Automatic Integration,}
\text{ Springer, 1983.}
\\]
