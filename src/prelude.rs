//! Convenience re-exports of all public integration functions.
//!
//! Import everything at once with:
//!
//! ```rust
//! use integrate::prelude::*;
//! ```
//!
//! # Re-exported symbols
//!
//! | Symbol | Description |
//! |---|---|
//! | [`adaptive_gauss_kronrod`] | Adaptive Gauss-Kronrod method, with [`AdaptiveOptions`], [`AdaptiveResult`] and [`AdaptiveStatus`] |
//! | [`TanhSinh`] | Tanh-sinh rule for singularities at a limit |
//! | [`adaptive_simpson_method`] | Adaptive Simpson's method with automatic step-size refinement |
//! | [`gauss_first_kind_chebyshev_rule`] | Gauss-Chebyshev quadrature rule of the first kind |
//! | [`gauss_hermite_rule`] | Gauss-Hermite quadrature rule for integrals over $(-\infty, +\infty)$ |
//! | [`gauss_kronrod_rule`] | Gauss-Kronrod rule returning integral and error estimate |
//! | [`gauss_laguerre_rule`] | Gauss-Laguerre quadrature rule for integrals over $[0, +\infty)$ |
//! | [`gauss_second_kind_chebyshev_rule`] | Gauss-Chebyshev quadrature rule of the second kind |
//! | [`legendre_rule`] | Gauss-Legendre quadrature rule |
//! | [`newton_rule`] | Newton's 3/8 rule |
//! | [`rectangle_rule`] | Midpoint rectangle rule |
//! | [`simpson_rule`] | Simpson's 1/3 rule |
//! | [`trapezoidal_rule`] | Trapezoidal rule |
//! | [`romberg_method`] | Romberg integration using Richardson extrapolation |
//! | [`KronrodPoints`] | Size of a Gauss-Kronrod rule |
//! | [`GaussLegendre`], [`GaussKronrod`], [`GaussHermite`], [`GaussLaguerre`], [`GaussChebyshev1`], [`GaussChebyshev2`] | Gauss rules that compute their nodes once; see [`crate::rules`] |
//! | [`IntegrateError`] | Error type of the fallible functions |
//! | `*_batch` (e.g. [`simpson_rule_batch`]) | Batch-integrand variant of every rule above except [`adaptive_simpson_method`]; see [`crate::batch`] |

pub use crate::adaptive_quadrature::{
    adaptive_gauss_kronrod, adaptive_simpson_method, AdaptiveOptions, AdaptiveResult,
    AdaptiveStatus, TanhSinh,
};
pub use crate::batch::{
    adaptive_gauss_kronrod_batch, gauss_first_kind_chebyshev_rule_batch, gauss_hermite_rule_batch,
    gauss_kronrod_rule_batch, gauss_laguerre_rule_batch, gauss_second_kind_chebyshev_rule_batch,
    legendre_rule_batch, newton_rule_batch, rectangle_rule_batch, romberg_method_batch,
    simpson_rule_batch, trapezoidal_rule_batch,
};
pub use crate::error::IntegrateError;
pub use crate::gauss_kronrod::{gauss_kronrod_rule, KronrodPoints};
pub use crate::gauss_quadrature::{
    gauss_first_kind_chebyshev_rule, gauss_hermite_rule, gauss_laguerre_rule,
    gauss_second_kind_chebyshev_rule, legendre_rule,
};
pub use crate::newton_cotes::{newton_rule, rectangle_rule, simpson_rule, trapezoidal_rule};
pub use crate::romberg::romberg_method;
pub use crate::rules::{
    GaussChebyshev1, GaussChebyshev2, GaussHermite, GaussKronrod, GaussLaguerre, GaussLegendre,
};
