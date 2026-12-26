# Adaptive Gauss-Kronrod

*Available from version 0.6.*

## Motivation

`adaptive_gauss_kronrod` is the method to try first for a difficult integrand. It is a port of
QAGS from [QUADPACK](https://www.netlib.org/quadpack/), the method behind SciPy's `quad`. It needs
few evaluations for a smooth integrand, and it can handle a singularity at a limit, such as
\\(\ln x\\) or \\(1/\sqrt x\\) at 0.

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
| `InvalidInput` | a limit or an option is not valid | NaN |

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
- **A singularity at a limit other than 0 costs accuracy.** In \\(1/\sqrt{1-x}\\), the subtraction
  loses digits when \\(x\\) is close to 1, and the error estimate cannot see it. Substitute the
  variable to move the singularity to 0.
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
