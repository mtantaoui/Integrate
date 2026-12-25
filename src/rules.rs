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
//! | [`GaussKronrod`] | $\int_a^b f(x)\\,dx$, with an error estimate |
//! | [`GaussHermite`] | $\int_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx$ |
//! | [`GaussLaguerre`] | $\int_0^{\infty} f(x)\\,e^{-x}\\,dx$ |
//! | [`GaussChebyshev1`] | $\int_{-1}^{1} f(x) / \sqrt{1-x^2}\\,dx$ |
//! | [`GaussChebyshev2`] | $\int_{-1}^{1} f(x) \sqrt{1-x^2}\\,dx$ |
//!
//! # Use in optimizers
//!
//! The nodes do not depend on the integrand, so if $f(x, \theta)$ is smooth in
//! $\theta$, the computed integral is too. This makes these rules suitable for
//! gradient-based optimizers, unlike adaptive methods.
//!
//! # Errors and invalid limits
//!
//! The number of points is checked once, by `new`. Integrating never fails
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
//!
//! # Several integrals at once
//!
//! `integrate_vec` integrates several functions on the same nodes in one pass,
//! so that work they share is done once. Typical uses are the gradient of an
//! integral with respect to its parameters, and several costs computed from one
//! signal:
//!
//! ```
//! use integrate::rules::GaussLegendre;
//!
//! let rule = GaussLegendre::<f64>::new(20)?;
//! let (mut scratch, mut out) = (Vec::new(), [0.0; 3]);
//!
//! // I(θ) = ∫₀² θ₀ e^(-θ₁t) dt, with ∂I/∂θ₀ and ∂I/∂θ₁
//! let theta = [3.0, 0.7];
//! rule.integrate_vec(
//!     |ts, values| {
//!         for (t, row) in ts.iter().zip(values.as_chunks_mut().0) {
//!             let e = (-theta[1] * t).exp();
//!             *row = [theta[0] * e, e, -theta[0] * t * e];
//!         }
//!     },
//!     0.0,
//!     2.0,
//!     &mut scratch,
//!     &mut out,
//! );
//! let e2 = (-2.0 * theta[1]).exp();
//! assert!((out[0] - theta[0] * (1.0 - e2) / theta[1]).abs() < 1e-13);
//! assert!((out[1] - (1.0 - e2) / theta[1]).abs() < 1e-13);
//! # Ok::<(), integrate::IntegrateError>(())
//! ```

use std::f64::consts::{FRAC_2_SQRT_PI, SQRT_2};

use num::Float;

use crate::{
    error::IntegrateError,
    gauss_kronrod::kronrod_interval,
    gauss_quadrature::{interval_rule, weighted_sum},
    nodes,
    utils::integrand::{to_float, with_batch, Integrand, Scalar},
};

pub use crate::gauss_kronrod::KronrodPoints;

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

/// Resizes `scratch` to `len` zeros, reusing its allocation.
fn zeroed<F: Float>(scratch: &mut Vec<F>, len: usize) -> &mut [F] {
    scratch.clear();
    scratch.resize(len, F::zero());
    scratch
}

/// Writes $\text{scale} \cdot \sum_i w_i\\,\text{values}_{ik}$ to `out[k]`, for
/// row-major `values`. Sums one column at a time, in `f64` and in node order,
/// so each result is the same as that of a separate scalar integral.
fn weighted_columns<F: Float>(values: &[F], weights: &[f64], scale: f64, out: &mut [F]) {
    let m = out.len();
    for (k, out) in out.iter_mut().enumerate() {
        let column = values.iter().skip(k).step_by(m);
        let sum: f64 = weights
            .iter()
            .zip(column)
            .fold(0.0, |sum, (w, v)| sum + w * v.to_f64().unwrap());
        *out = to_float(sum * scale);
    }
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

    /// Integrates `out.len()` functions on the same nodes in one pass.
    ///
    /// `f(nodes, values)` is called once with all the nodes $x_i$ in
    /// $[a, b]$. It writes the value of function $k$ at $x_i$ to
    /// `values[i * m + k]`, where `m = out.len()`; `values` starts filled with
    /// zeros. `out[k]` receives the integral of function $k$.
    ///
    /// Limits are treated as in [`integrate`](Self::integrate). `f` is not
    /// called if a limit is invalid, if `a == b`, or if `out` is empty.
    /// `scratch` is grown when needed and can be reused across calls.
    pub fn integrate_vec(
        &self,
        mut f: impl FnMut(&[F], &mut [F]),
        a: F,
        b: F,
        scratch: &mut Vec<F>,
        out: &mut [F],
    ) {
        if !(a.is_finite() && b.is_finite()) {
            return out.fill(F::nan());
        }
        if a == b || out.is_empty() {
            return out.fill(F::zero());
        }
        let (lower, upper) = (a.min(b), a.max(b));
        let two = F::one() + F::one();
        let c = (upper - lower) / two;
        let d = (upper + lower) / two;

        let n = self.nodes.len();
        let (nodes, values) = zeroed(scratch, n * (out.len() + 1)).split_at_mut(n);
        for (x, t) in nodes.iter_mut().zip(&self.nodes) {
            *x = c * *t + d;
        }
        f(nodes, values);

        let c = c.to_f64().unwrap();
        weighted_columns(values, &self.weights, if a < b { c } else { -c }, out);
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

/// Gauss-Kronrod rule for $\int_a^b f(x)\\,dx$ with an error estimate.
///
/// ```
/// use integrate::rules::{GaussKronrod, KronrodPoints};
///
/// let rule = GaussKronrod::<f64>::new(KronrodPoints::G7K15);
/// let (integral, error) = rule.integrate(f64::exp, 0.0, 1.0);
/// assert!((integral - (std::f64::consts::E - 1.0)).abs() < 1e-14);
/// assert!(error < 1e-12);
/// ```
#[derive(Debug, Clone)]
pub struct GaussKronrod<F> {
    nodes: Vec<F>,
    weights: Vec<f64>,
    /// Weights of the embedded Gauss rule, 0 for the Kronrod-only nodes.
    gauss_weights: Vec<f64>,
}

impl<F: Float> GaussKronrod<F> {
    /// Creates the rule of the given size.
    pub fn new(points: KronrodPoints) -> Self {
        let table = points.table();
        let (weights, gauss_weights) = (0..table.len())
            .map(|j| table.weights(j))
            .map(|[kronrod, gauss]| (kronrod, gauss))
            .unzip();
        Self {
            nodes: (0..table.len()).map(|j| to_float(table.node(j))).collect(),
            weights,
            gauss_weights,
        }
    }

    /// The nodes on $[-1, 1]$, in ascending order.
    pub fn nodes(&self) -> &[F] {
        &self.nodes
    }

    /// The Kronrod weights on $[-1, 1]$, in the order of
    /// [`nodes`](Self::nodes).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Approximates $\int_a^b f(x)\\,dx$. Returns `(integral, error)`, where
    /// `error` is the difference between the Kronrod rule and its embedded
    /// Gauss rule.
    ///
    /// Returns `(NaN, NaN)` if a limit is NaN or infinite, `(0, 0)` if
    /// `a == b` (without evaluating `f`), and the integral
    /// $-\int_b^a f(x)\\,dx$ if `a > b`.
    pub fn integrate(&self, f: impl Fn(F) -> F, a: F, b: F) -> (F, F) {
        self.apply(&mut Scalar(f), a, b)
    }

    /// Same as [`integrate`](Self::integrate) for an integrand that overwrites
    /// a slice of nodes with its values. See the [module docs](self).
    pub fn integrate_batch(
        &self,
        f: impl FnMut(&mut [F]),
        a: F,
        b: F,
        scratch: &mut Vec<F>,
    ) -> (F, F) {
        with_batch(f, scratch, |f| self.apply(f, a, b))
    }

    fn apply(&self, f: &mut impl Integrand<F>, a: F, b: F) -> (F, F) {
        if !(a.is_finite() && b.is_finite()) {
            return (F::nan(), F::nan());
        }
        if a == b {
            return (F::zero(), F::zero());
        }
        let (integral, error) = kronrod_interval(
            f,
            self.nodes.len(),
            |j| self.nodes[j],
            |j| [self.weights[j], self.gauss_weights[j]],
            a.min(b),
            a.max(b),
        );
        (if a < b { integral } else { -integral }, error)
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

            /// Integrates `out.len()` functions on the same nodes in one pass.
            ///
            /// `f(nodes, values)` is called once with all the nodes $x_i$. It
            /// writes the value of function $k$ at $x_i$ to
            /// `values[i * m + k]`, where `m = out.len()`; `values` starts
            /// filled with zeros. `out[k]` receives the integral of function
            /// $k$ times the weight function.
            ///
            /// `f` is not called if `out` is empty. `scratch` is grown when
            /// needed and can be reused across calls.
            pub fn integrate_vec(
                &self,
                mut f: impl FnMut(&[F], &mut [F]),
                scratch: &mut Vec<F>,
                out: &mut [F],
            ) {
                if out.is_empty() {
                    return;
                }
                let values = zeroed(scratch, self.nodes.len() * out.len());
                f(&self.nodes, values);
                weighted_columns(values, &self.weights, 1.0, out);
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

impl<F: Float> GaussHermite<F> {
    /// Expected value $E[f(X)]$ of a normal variable $X \sim N(\mu, \sigma^2)$:
    /// $$E[f(X)] \approx \frac{1}{\sqrt\pi} \sum_{i=1}^n w_i f(\mu + \sqrt2\\,\sigma x_i),$$
    /// exact for polynomials of degree up to $2n - 1$.
    ///
    /// `sigma` is the standard deviation, not the variance. If it is 0, the
    /// result is `f(mu)`. The result is NaN if `sigma` is negative, or if `mu`
    /// or `sigma` is NaN or infinite.
    ///
    /// For a function of several independent normal variables, nest the calls,
    /// one per variable. This takes $n^d$ evaluations in $d$ dimensions, so it
    /// is practical only for small $d$.
    ///
    /// ```
    /// use integrate::rules::GaussHermite;
    ///
    /// let rule = GaussHermite::<f64>::new(20)?;
    ///
    /// // Mean of a lognormal variable: E[e^X] = e^(μ + σ²/2)
    /// let mean = rule.expect_normal(f64::exp, 0.1, 0.5);
    /// assert!((mean - (0.1_f64 + 0.125).exp()).abs() < 1e-14);
    ///
    /// // Two independent variables: E[(X + Y)²] = 1² + 2²
    /// let sum = rule.expect_normal(
    ///     |x| rule.expect_normal(|y| (x + y).powi(2), 0.0, 2.0),
    ///     0.0,
    ///     1.0,
    /// );
    /// assert!((sum - 5.0).abs() < 1e-13);
    /// # Ok::<(), integrate::IntegrateError>(())
    /// ```
    pub fn expect_normal(&self, f: impl Fn(F) -> F, mu: F, sigma: F) -> F {
        self.expect(&mut Scalar(f), mu, sigma)
    }

    /// Same as [`expect_normal`](Self::expect_normal) for an integrand that
    /// overwrites a slice of nodes with its values. See the
    /// [module docs](self).
    pub fn expect_normal_batch(
        &self,
        f: impl FnMut(&mut [F]),
        mu: F,
        sigma: F,
        scratch: &mut Vec<F>,
    ) -> F {
        with_batch(f, scratch, |f| self.expect(f, mu, sigma))
    }

    fn expect(&self, f: &mut impl Integrand<F>, mu: F, sigma: F) -> F {
        if !(mu.is_finite() && sigma.is_finite() && sigma >= F::zero()) {
            return F::nan();
        }
        if sigma == F::zero() {
            return to_float(weighted_sum(f, |_| mu, &[1.0]));
        }
        let scale = to_float::<F>(SQRT_2) * sigma;
        let sum = weighted_sum(f, |i| mu + scale * self.nodes[i], &self.weights);
        to_float(sum * (FRAC_2_SQRT_PI / 2.0))
    }
}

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
