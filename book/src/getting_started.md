# Getting Started

## Installation

Add `integrate` to your `Cargo.toml`:

```toml
[dependencies]
integrate = "0.6"
```

## Your First Integral

Let's compute \\(\int_0^1 e^x \\, dx = e - 1 \approx 1.71828\\) using the trapezoidal rule:

```rust,editable
use integrate::newton_cotes::trapezoidal_rule;

let result = trapezoidal_rule(|x: f64| x.exp(), 0.0_f64, 1.0_f64, 1_000_usize);
println!("Result:   {:.6}", result);
println!("Exact:    {:.6}", std::f64::consts::E - 1.0);
```

## Using the Prelude

For convenience, you can import the integration functions and rule types at once with:

```rust
use integrate::prelude::*;
```

The functions for sampled data and for nodes and weights stay in their own modules,
`integrate::sampled` and `integrate::nodes`.

## Choosing a Method

| You want to integrate… | Recommended method |
|---|---|
| A smooth function on \\([a, b]\\) | `legendre_rule` or `trapezoidal_rule` |
| A function with variable smoothness | `adaptive_simpson_method` |
| A smooth function to high precision | `romberg_method` |
| \\(f(x)\\,e^{-x}\\) over \\([0, \infty)\\) | `gauss_laguerre_rule` |
| \\(f(x)\\,e^{-x^2}\\) over \\((-\infty, \infty)\\) | `gauss_hermite_rule` |
| \\(f(x)/\sqrt{1-x^2}\\) over \\([-1,1]\\) | `gauss_first_kind_chebyshev_rule` |
| \\(f(x)\sqrt{1-x^2}\\) over \\([-1,1]\\) | `gauss_second_kind_chebyshev_rule` |
| A difficult function, e.g. singular at a limit, or an infinite interval | `adaptive_gauss_kronrod` (from 0.6) |
| A function with a strong singularity at a limit | `TanhSinh` (from 0.6) |
| A smooth function, with an error estimate | `gauss_kronrod_rule` |
| The same kind of integral many times | the types in `integrate::rules` |
| A function of several variables | `qmc_integrate` in `integrate::qmc` (from 0.6) |
| Measured or simulated samples | `trapezoid` or `simpson` in `integrate::sampled` |

## Reusing a Rule

The rule functions compute their nodes on every call. To evaluate many integrals, create the
rule once:

```rust,editable
use integrate::rules::GaussLegendre;

let rule = GaussLegendre::<f64>::new(20).unwrap();
for theta in [0.5, 1.0, 2.0] {
    let integral = rule.integrate(|x| (theta * x).exp(), 0.0, 1.0);
    println!("{integral:.6}");
}
```

See [Using Integrate inside an optimizer](./optimizer.md) for more.

## Generics: f32 and f64

Every rule is generic over the float type: an `F -> F` integrand gives a result in `F`.
Sums are accumulated in `f64` either way.

```rust,editable
use integrate::newton_cotes::simpson_rule;

let result: f32 = simpson_rule(|x: f32| x * x, 0.0, 1.0, 1_000_usize);
println!("{:.6}", result); // ≈ 0.333333
```

If your function mixes the two types, integrate in `f64` and cast in the closure:

```rust,editable
use integrate::newton_cotes::simpson_rule;

fn g(x: f32) -> f64 {
    (x * x) as f64
}

let result: f64 = simpson_rule(|x: f64| g(x as f32), 0.0, 1.0, 1_000_usize);
println!("{:.6}", result); // ≈ 0.333333
```
