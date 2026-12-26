# Tanh-Sinh

*Available from version 0.6.*

## Motivation

`TanhSinh` is made for integrands that are singular at a limit, such as \\(x^{-0.9}\\) at 0. It
reaches nearly full accuracy with few evaluations. When the singularity is at a limit other than 0,
it needs the distance to that limit; see below.

## Example

```rust,editable
use integrate::adaptive_quadrature::TanhSinh;

// Up to 10 levels; the nodes are computed once, here
let rule = TanhSinh::<f64>::new(10)?;

// ∫₀¹ ln(x)/√x dx = -4, with a relative tolerance of 1e-12
let result = rule.integrate(|x| x.ln() / x.sqrt(), 0.0, 1.0, 1e-12);
println!("{:.12}, {:?}", result.value, result.status);
# Ok::<(), integrate::IntegrateError>(())
```

The result has the same fields as that of
[Adaptive Gauss-Kronrod](adaptive_gauss_kronrod.md#status). Check `status` before using the value.

## Singularities at a limit other than 0

Take \\(\int_0^1 \frac{dx}{\sqrt{1-x}} = 2\\). Close to 1, floating-point numbers are too far apart to
compute \\(1 - x\\) accurately. `integrate_with_distances` solves this: it also passes the distances
from \\(x\\) to both limits, computed without a subtraction.

```rust,editable
use integrate::adaptive_quadrature::TanhSinh;

let rule = TanhSinh::<f64>::new(10)?;

let f = |_x: f64, _from_a: f64, to_b: f64| 1.0 / to_b.sqrt();
let result = rule.integrate_with_distances(f, 0.0, 1.0, 1e-12);
println!("{:.15}", result.value);
# Ok::<(), integrate::IntegrateError>(())
```

True errors and evaluations on \\([0, 1]\\), with a relative tolerance of \\(10^{-12}\\):

| Integrand | Tanh-sinh, with distances | Tanh-sinh | Adaptive Gauss-Kronrod |
|---|---|---|---|
| \\(e^x\\) | 0e0, 195 evaluations | 2e-16, 148 evaluations | 2e-16, 21 evaluations |
| \\(x^{-0.9}\\) | 4e-15, 97 evaluations | 4e-15, 74 evaluations | 2e-13, 231 evaluations |
| \\(1/\sqrt{1-x}\\) | 4e-16, 97 evaluations | 2e-8, 148 evaluations | 1e-13, 231 evaluations |
| \\((1-x)^{-0.9}\\) | 4e-15, 97 evaluations | 3e-1, 148 evaluations | 7e-12, 1365 evaluations |

Without the distances, prefer adaptive Gauss-Kronrod when the singularity is not at 0: its
extrapolation makes up for most of the lost digits.

## How it works

The substitution \\(x = \tanh(\frac{\pi}{2} \sinh t)\\) moves the limits to infinity, where the new
integrand decreases extremely fast, even if \\(f\\) is infinite there. The trapezoidal rule is then
very accurate. Each level halves the step and reuses all the previous points. The number of correct
digits roughly doubles at each level.

The error estimate is the difference between the last two levels, plus an estimate of the part
next to the limits that the points cannot reach.

## Limitations

- **Split the integral at singularities, corners and jumps inside the interval.** They make the
  method very slow.
- **The limits must be finite.** For infinite limits, use
  [Adaptive Gauss-Kronrod](adaptive_gauss_kronrod.md#infinite-limits).
- **The tolerance is relative,** so an integral equal to 0 gives the status `RoundOff`. Use `abs_err`
  to judge the result.
- **Without the distances, the estimate can be too small** next to a strong singularity at a limit
  other than 0, because the values of the integrand are themselves inaccurate.
- **Do not use it inside a gradient-based optimizer.** The number of levels depends on the integrand;
  see [Using Integrate inside an optimizer](../optimizer.md).

## References

\\[
[1]: \text{Takahasi H., Mori M., }
\textit{Double Exponential Formulas for Numerical Integration,}
\text{ Publications of RIMS, Kyoto University, 1974.}
\\]
