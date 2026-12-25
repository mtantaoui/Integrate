// #![feature(test)]

//! A lightweight Rust library for numerical integration of real-valued functions.
//!
//! `integrate` approximates definite integrals of the form
//!
//! $$\int_a^b f(x)\\, dx$$
//!
//! using Newton-Cotes formulas, Gaussian quadrature, Romberg's method, and
//! adaptive techniques.
//!
//! # Methods
//!
//! ## Newton-Cotes ([`newton_cotes`])
//!
//! | Function | Description |
//! |---|---|
//! | [`newton_cotes::rectangle_rule`] | Midpoint rectangle rule |
//! | [`newton_cotes::trapezoidal_rule`] | Trapezoidal rule |
//! | [`newton_cotes::simpson_rule`] | Simpson's 1/3 rule |
//! | [`newton_cotes::newton_rule`] | Newton's 3/8 rule |
//!
//! ## Gaussian Quadrature ([`gauss_quadrature`])
//!
//! | Function | Description |
//! |---|---|
//! | [`gauss_quadrature::legendre_rule`] | Gauss-Legendre rule |
//! | [`gauss_quadrature::gauss_laguerre_rule`] | Gauss-Laguerre rule |
//! | [`gauss_quadrature::gauss_hermite_rule`] | Gauss-Hermite rule |
//! | [`gauss_quadrature::gauss_first_kind_chebyshev_rule`] | Gauss-Chebyshev rule (first kind) |
//! | [`gauss_quadrature::gauss_second_kind_chebyshev_rule`] | Gauss-Chebyshev rule (second kind) |
//!
//! ## Gauss-Kronrod ([`gauss_kronrod`])
//!
//! | Function | Description |
//! |---|---|
//! | [`gauss_kronrod::gauss_kronrod_rule`] | Gauss-Kronrod rule (15 to 61 points, returns integral + error estimate) |
//!
//! ## Adaptive Quadrature ([`adaptive_quadrature`])
//!
//! | Function | Description |
//! |---|---|
//! | [`adaptive_quadrature::adaptive_simpson_method`] | Adaptive Simpson's method |
//!
//! ## Romberg ([`romberg`])
//!
//! | Function | Description |
//! |---|---|
//! | [`romberg::romberg_method`] | Romberg integration |
//!
//! ## Reusable rules ([`rules`])
//!
//! Rule objects compute their nodes once, for evaluating many integrals with
//! the same number of points:
//!
//! | Type | Same rule as |
//! |---|---|
//! | [`rules::GaussLegendre`] | [`gauss_quadrature::legendre_rule`] |
//! | [`rules::GaussKronrod`] | [`gauss_kronrod::gauss_kronrod_rule`] |
//! | [`rules::GaussHermite`] | [`gauss_quadrature::gauss_hermite_rule`] |
//! | [`rules::GaussLaguerre`] | [`gauss_quadrature::gauss_laguerre_rule`] |
//! | [`rules::GaussChebyshev1`] | [`gauss_quadrature::gauss_first_kind_chebyshev_rule`] |
//! | [`rules::GaussChebyshev2`] | [`gauss_quadrature::gauss_second_kind_chebyshev_rule`] |
//!
//! ## Sampled data ([`sampled`])
//!
//! Integrals of existing values instead of a function:
//!
//! | Function | Description |
//! |---|---|
//! | [`sampled::trapezoid`] | Trapezoidal rule, evenly spaced samples |
//! | [`sampled::trapezoid_xy`] | Trapezoidal rule, samples at given abscissas |
//! | [`sampled::simpson`] | Simpson's rule, evenly spaced samples |
//! | [`sampled::cumulative_trapezoid`] | Running trapezoidal integral |
//!
//! ## Nodes and weights ([`nodes`])
//!
//! The nodes and weights behind the Gauss rules, for building your own sums:
//!
//! | Function | Weight function | Domain |
//! |---|---|---|
//! | [`nodes::gauss_legendre`] | $1$ | $[-1, 1]$ |
//! | [`nodes::gauss_hermite`] | $e^{-x^2}$ | $(-\infty, \infty)$ |
//! | [`nodes::gauss_laguerre`] | $e^{-x}$ | $[0, \infty)$ |
//! | [`nodes::gauss_chebyshev1`] | $1/\sqrt{1-x^2}$ | $(-1, 1)$ |
//! | [`nodes::gauss_chebyshev2`] | $\sqrt{1-x^2}$ | $[-1, 1]$ |
//!
//! ## Batch integrands ([`batch`])
//!
//! Every fixed-node rule has a `_batch` variant whose integrand evaluates a
//! whole slice of nodes in place (e.g. with SIMD math libraries):
//!
//! | Function | Scalar counterpart |
//! |---|---|
//! | [`batch::rectangle_rule_batch`] | [`newton_cotes::rectangle_rule`] |
//! | [`batch::trapezoidal_rule_batch`] | [`newton_cotes::trapezoidal_rule`] |
//! | [`batch::simpson_rule_batch`] | [`newton_cotes::simpson_rule`] |
//! | [`batch::newton_rule_batch`] | [`newton_cotes::newton_rule`] |
//! | [`batch::legendre_rule_batch`] | [`gauss_quadrature::legendre_rule`] |
//! | [`batch::gauss_laguerre_rule_batch`] | [`gauss_quadrature::gauss_laguerre_rule`] |
//! | [`batch::gauss_hermite_rule_batch`] | [`gauss_quadrature::gauss_hermite_rule`] |
//! | [`batch::gauss_first_kind_chebyshev_rule_batch`] | [`gauss_quadrature::gauss_first_kind_chebyshev_rule`] |
//! | [`batch::gauss_second_kind_chebyshev_rule_batch`] | [`gauss_quadrature::gauss_second_kind_chebyshev_rule`] |
//! | [`batch::gauss_kronrod_rule_batch`] | [`gauss_kronrod::gauss_kronrod_rule`] |
//! | [`batch::romberg_method_batch`] | [`romberg::romberg_method`] |
//!
//! # Quick Start
//!
//! ```rust
//! use integrate::prelude::*;
//! let result = trapezoidal_rule(|x: f64| x.exp(), 0.0, 1.0, 1000_usize);
//! assert!((result - (std::f64::consts::E - 1.0)).abs() < 1e-6);
//! ```
//!
//! # Caveats
//!
//! All of the numerical integration techniques listed above assume that
//! the integrand is continuous on the interval of integration. The error
//! estimates generally require that the integrands are differentiable of
//! whatever order is required so that the formula for the error estimate
//! makes sense. Below is a checklist to verify before using any of these
//! algorithms.
//!
//! ### Integrand checklist
//!
//! - Are there any singularities of the integrand in the interval of integration?
//!
//!     - If there are, then can they be removed?
//!
//!     - A function which has jump discontinuities can be integrated by splitting
//!       the interval of integration into subintervals on which the function is
//!       continuous, then numerically integrating over each subinterval and summing
//!       the results.
//!
//!     - Using integration by parts, certain types of singular integrals can be
//!       expressed as the sum of a closed-form term and a non-singular integral.
//!
//!     - In other cases, an approximation of the integral in a small neighborhood of
//!       the singularity can be obtained analytically, and the interval of integration
//!       can be split so that numerical integration is used on the non-singular parts.
//!
//! - Does the function oscillate over the region of integration? If so, make sure
//!   that the step size is smaller than the wavelength of the function. The interval
//!   can also be split into subintervals of half a wavelength each.

pub mod adaptive_quadrature;
pub mod batch;
pub mod error;
pub mod gauss_kronrod;
pub mod gauss_quadrature;
pub mod newton_cotes;
pub mod nodes;
pub mod prelude;
pub mod romberg;
pub mod rules;
pub mod sampled;
mod utils;

pub use error::IntegrateError;
