//! Gauss rules that compute their nodes once and reuse them.
//!
//! The functions in [`gauss_quadrature`](crate::gauss_quadrature) compute the
//! nodes and weights on every call. When many integrals use the same number of
//! points, for example inside an optimizer, create a rule object instead:
//!
//! ```
//! use integrate::rules::GaussLegendre;
//!
//! let rule = GaussLegendre::<f64>::new(20)?;
//!
//! // ∫₀¹ e^(θx) dx = (e^θ - 1) / θ
//! for theta in [0.5, 1.0, 2.0] {
//!     let integral = rule.integrate(|x| (theta * x).exp(), 0.0, 1.0);
//!     assert!((integral - (theta.exp() - 1.0) / theta).abs() < 1e-14);
//! }
//! # Ok::<(), integrate::IntegrateError>(())
//! ```
//!
//! | Rule | Integral |
//! |---|---|
//! | [`GaussLegendre`] | $\int_a^b f(x)\\,dx$ |
//! | [`GaussHermite`] | $\int_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx$ |
//! | [`GaussLaguerre`] | $\int_0^{\infty} f(x)\\,e^{-x}\\,dx$ |
//! | [`GaussChebyshev1`] | $\int_{-1}^{1} f(x) / \sqrt{1-x^2}\\,dx$ |
//! | [`GaussChebyshev2`] | $\int_{-1}^{1} f(x) \sqrt{1-x^2}\\,dx$ |
//!
//! # Errors and invalid limits
//!
//! The number of points is validated once, by `new`. Integrating never fails
//! and never panics (unless the integrand does): invalid limits give NaN.
//!
//! # Batch integrands
//!
//! Each rule has an `integrate_batch` method whose integrand overwrites a slice
//! of nodes with its values, like the functions in [`batch`](crate::batch). It
//! works in a buffer supplied by the caller, which is grown when needed and can
//! be reused across calls and rules, so repeated calls do not allocate. Slices
//! have at most [`CHUNK_SIZE`](crate::batch::CHUNK_SIZE) elements.
//!
//! ```
//! use integrate::rules::GaussHermite;
//!
//! let rule = GaussHermite::<f64>::new(10)?;
//! let mut scratch = Vec::new();
//!
//! // ∫ x² e^(-x²) dx = √π / 2
//! let square = |xs: &mut [f64]| xs.iter_mut().for_each(|x| *x *= *x);
//! let integral = rule.integrate_batch(square, &mut scratch);
//! assert!((integral - std::f64::consts::PI.sqrt() / 2.0).abs() < 1e-14);
//! # Ok::<(), integrate::IntegrateError>(())
//! ```

use num::Float;

use crate::{
    error::IntegrateError,
    gauss_quadrature::{interval_rule, weighted_sum},
    nodes,
    utils::integrand::{to_float, with_batch, Integrand, Scalar},
};

/// Computes the nodes (as `F`) and weights of an `n`-point rule.
fn build<F: Float>(
    n: usize,
    generator: fn(usize) -> (Vec<f64>, Vec<f64>),
) -> Result<(Vec<F>, Vec<f64>), IntegrateError> {
    if n == 0 {
        return Err(IntegrateError::InvalidOrder);
    }
    let (nodes, weights) = generator(n);
    Ok((nodes.into_iter().map(to_float).collect(), weights))
}

/// Gauss-Legendre rule for $\int_a^b f(x)\\,dx$, exact for polynomials of
/// degree up to $2n - 1$.
#[derive(Debug, Clone)]
pub struct GaussLegendre<F> {
    nodes: Vec<F>,
    weights: Vec<f64>,
}

impl<F: Float> GaussLegendre<F> {
    /// Creates the `n`-point rule.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidOrder`] if `n` is zero.
    pub fn new(n: usize) -> Result<Self, IntegrateError> {
        let (nodes, weights) = build(n, nodes::gauss_legendre)?;
        Ok(Self { nodes, weights })
    }

    /// The nodes on $[-1, 1]$, in ascending order.
    pub fn nodes(&self) -> &[F] {
        &self.nodes
    }

    /// The weights on $[-1, 1]$, in the order of [`nodes`](Self::nodes).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Approximates $\int_a^b f(x)\\,dx$.
    ///
    /// Returns NaN if a limit is NaN or infinite, 0 if `a == b` (without
    /// evaluating `f`), and $-\int_b^a f(x)\\,dx$ if `a > b`.
    pub fn integrate(&self, f: impl Fn(F) -> F, a: F, b: F) -> F {
        self.apply(&mut Scalar(f), a, b)
    }

    /// Same as [`integrate`](Self::integrate) for an integrand that overwrites
    /// a slice of nodes with its values. See the [module docs](self).
    pub fn integrate_batch(&self, f: impl FnMut(&mut [F]), a: F, b: F, scratch: &mut Vec<F>) -> F {
        with_batch(f, scratch, |f| self.apply(f, a, b))
    }

    fn apply(&self, f: &mut impl Integrand<F>, a: F, b: F) -> F {
        if !(a.is_finite() && b.is_finite()) {
            F::nan()
        } else if a == b {
            F::zero()
        } else if a < b {
            interval_rule(f, &self.nodes, &self.weights, a, b)
        } else {
            -interval_rule(f, &self.nodes, &self.weights, b, a)
        }
    }
}

/// Defines a rule with a fixed domain and weight function.
macro_rules! weighted_rule {
    ($(#[$doc:meta])* $name:ident, $generator:path, $integral:literal) => {
        $(#[$doc])*
        #[derive(Debug, Clone)]
        pub struct $name<F> {
            nodes: Vec<F>,
            weights: Vec<f64>,
        }

        impl<F: Float> $name<F> {
            /// Creates the `n`-point rule.
            ///
            /// # Errors
            ///
            /// Returns [`IntegrateError::InvalidOrder`] if `n` is zero.
            pub fn new(n: usize) -> Result<Self, IntegrateError> {
                let (nodes, weights) = build(n, $generator)?;
                Ok(Self { nodes, weights })
            }

            /// The nodes, in ascending order.
            pub fn nodes(&self) -> &[F] {
                &self.nodes
            }

            /// The weights, in the order of [`nodes`](Self::nodes).
            pub fn weights(&self) -> &[f64] {
                &self.weights
            }

            #[doc = concat!("Approximates ", $integral, ".")]
            ///
            /// The weight function is part of the rule: pass only $f$.
            pub fn integrate(&self, f: impl Fn(F) -> F) -> F {
                self.apply(&mut Scalar(f))
            }

            /// Same as [`integrate`](Self::integrate) for an integrand that
            /// overwrites a slice of nodes with its values. See the
            /// [module docs](self).
            pub fn integrate_batch(&self, f: impl FnMut(&mut [F]), scratch: &mut Vec<F>) -> F {
                with_batch(f, scratch, |f| self.apply(f))
            }

            fn apply(&self, f: &mut impl Integrand<F>) -> F {
                to_float(weighted_sum(f, |i| self.nodes[i], &self.weights))
            }
        }
    };
}

weighted_rule!(
    /// Gauss-Hermite rule for $\int_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx$,
    /// exact for polynomials $f$ of degree up to $2n - 1$.
    GaussHermite,
    nodes::gauss_hermite,
    r"$\int_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx$"
);

weighted_rule!(
    /// Gauss-Laguerre rule for $\int_0^{\infty} f(x)\\,e^{-x}\\,dx$, exact for
    /// polynomials $f$ of degree up to $2n - 1$.
    GaussLaguerre,
    nodes::gauss_laguerre,
    r"$\int_0^{\infty} f(x)\\,e^{-x}\\,dx$"
);

weighted_rule!(
    /// Gauss-Chebyshev rule of the first kind for
    /// $\int_{-1}^{1} f(x) / \sqrt{1-x^2}\\,dx$, exact for polynomials $f$ of
    /// degree up to $2n - 1$.
    GaussChebyshev1,
    nodes::gauss_chebyshev1,
    r"$\int_{-1}^{1} f(x) / \sqrt{1-x^2}\\,dx$"
);

weighted_rule!(
    /// Gauss-Chebyshev rule of the second kind for
    /// $\int_{-1}^{1} f(x) \sqrt{1-x^2}\\,dx$, exact for polynomials $f$ of
    /// degree up to $2n - 1$.
    GaussChebyshev2,
    nodes::gauss_chebyshev2,
    r"$\int_{-1}^{1} f(x) \sqrt{1-x^2}\\,dx$"
);
