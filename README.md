# Integrate

![Integrate Logo](./book/src/images/Integrate.png)

<h3 style="text-align:center;">

[![Integrate crate](https://img.shields.io/crates/v/integrate.svg)](https://crates.io/crates/integrate)
[![Integrate documentation](https://img.shields.io/docsrs/integrate/latest)](https://docs.rs/integrate)
![minimum rustc 1.89](https://img.shields.io/badge/rustc-1.89+-red.svg)
[![build status](https://github.com/mtantaoui/Integrate/actions/workflows/rust-ci.yml/badge.svg)](https://github.com/mtantaoui/Integrate/actions)
![Downloads](https://img.shields.io/crates/d/integrate)
[![libs.tech recommends](https://libs.tech/project/780504452/badge.svg)](https://libs.tech/project/780504452/integrate)

</h3>

Integrate is a small, lightweight Rust library for performing numerical integration of real-valued functions. It is designed to integrate functions, providing a simple and efficient way to approximate definite integrals using various numerical methods.

Numerical integration is concerned with developing algorithms to
approximate the integral of a function $f(x)$. The most commonly used algorithms
are Newton-Cotes formulas, Romberg's method, Gaussian quadrature, and to
lesser extents Hermite's formulas and certain adaptive techniques.

## Quick start

```toml
[dependencies]
integrate = "0.5"
```

Create a rule once, then reuse it for as many integrals as you need:

```rust
use integrate::rules::GaussLegendre;

// 20 nodes, computed once
let rule = GaussLegendre::<f64>::new(20).unwrap();

// ∫₀¹ e^(θx) dx for several θ
for theta in [0.5, 1.0, 2.0] {
    let integral = rule.integrate(|x| (theta * x).exp(), 0.0, 1.0);
    println!("{integral:.12}");
}
```

For a single integral, call a function directly:

```rust
use integrate::prelude::*;

let integral = simpson_rule(|x: f64| x.sin(), 0.0, 1.0, 100_usize);
let (value, error) = gauss_kronrod_rule(|x: f64| x.exp(), 0.0, 1.0, KronrodPoints::G7K15);
```

The [book](https://mtantaoui.github.io/Integrate/) explains each method, and how to
[use the crate inside an optimizer](https://mtantaoui.github.io/Integrate/optimizer.html).

## Features

- **Reusable rules** that compute their nodes once, never panic on invalid limits, and can
  evaluate batches of nodes, several integrals in one pass, or expected values under a normal
  distribution.
- **Functions of several variables**, by quasi-Monte Carlo, with an error estimate, and the
  Sobol and Halton sequences behind it (from 0.6).
- **Integrals of sampled data**, such as measurements or simulated trajectories.
- **Nodes and weights** of the Gauss rules, for building your own sums.
- **Batch integrands** that evaluate a whole slice of nodes at once, for example with SIMD.

Integrate supports a variety of numerical integration techniques:

- Newton-Cotes methods:

  - Rectangle Rule.
  - Trapezoidal Rule.
  - Simpson's Rule.
  - Newton's 3/8 Rule.

- Gauss quadrature methods:

  - Gauss-Legendre.
  - Gauss-Laguerre.
  - Gauss-Hermite.
  - Gauss-Chebyshev First Kind.
  - Gauss-Chebyshev Second Kind.
  - Gauss-Kronrod, with an error estimate.

- Adaptive Methods:

  - Adaptive Gauss-Kronrod, QUADPACK's QAGS and QAGI, also for singularities at the limits and
    infinite intervals (from 0.6)
  - Tanh-sinh, for strong singularities at a limit (from 0.6)
  - Adaptive Simpson's method

- Romberg’s method.

## Caveats

All of the numerical integration techniques listed above assume that
the integrand is continuous on the interval of integration. The error
estimates generally require that the integrands are differentiable of
whatever order is required so that the formula for the error estimate
makes sense. Below is a check list which one should verify before using
any of the numerical algorithms.

### Integrand check list

- Are there any singularities of the integrand in the interval of integration?

  - If there are, then can they be removed?

  - A function which has jump discontinuities can be integrated by splitting
    the interval of integration into subintervals on which the function is continuous,
    and then numerically integrate over each subinterval and add the results.

  - Using integration by parts certain types of singular integrals can be
    expressed as the sum of a function and a non-singular integral.

  - In other cases, an approximation of the integral in a small neighborhood of
    the singularity can be obtained by hand and the interval of integration can be
    split into three intervals in which numerical integration can be used on
    two of them.

- Does the function oscillate over the region of integration? If it does,
  then make sure that the step size is chosen to be smaller than the wave length
  of the function. The interval of integration can also be split into subintervals
  in which each subinterval is half a wave length and the algorithm is applied
  to each subinterval.

### Contribution

Feel free to submit issues or pull requests for bug fixes, new features, or other improvements. Contributions are welcome!

### License

This project is licensed under the MIT License – see the LICENSE file for details. Opening a pull request is assumed to signal agreement with these licensing terms.
