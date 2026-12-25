//! Nodes and weights of the Gaussian quadrature rules.
//!
//! Each function returns `(nodes, weights)` for an $n$-point rule, such that
//! $$\int f(x)\\,w(x)\\,dx \approx \sum_{i=1}^n w_i f(x_i),$$
//! which is exact when $f$ is a polynomial of degree at most $2n - 1$. The
//! weight function $w(x)$ is already accounted for: evaluate only $f$.
//!
//! Use these when an integral is evaluated many times and the nodes should be
//! computed once, or when the sum itself needs customizing:
//!
//! ```
//! use integrate::nodes::gauss_legendre;
//!
//! let (nodes, weights) = gauss_legendre(10);
//!
//! // ∫_a^b cos(θx) dx for many θ, with the nodes computed once.
//! let (a, b) = (0.0, 1.0);
//! let (half, mid) = ((b - a) / 2.0, (a + b) / 2.0);
//! for theta in [0.5_f64, 1.0, 2.0] {
//!     let sum: f64 = nodes
//!         .iter()
//!         .zip(&weights)
//!         .map(|(x, w)| w * (theta * (mid + half * x)).cos())
//!         .sum();
//!     assert!((half * sum - theta.sin() / theta).abs() < 1e-14);
//! }
//! ```
//!
//! All functions compute in `f64`, return the nodes in ascending order, and
//! return two empty vectors for `n == 0`.

use crate::utils::{
    chebyshev::{roots_first_kind_chebyshev, roots_second_kind_chebyshev},
    hermite::roots_hermite,
    laguerre::roots_laguerre,
    legendre::legendre_node,
};

/// Nodes and weights of the $n$-point Gauss-Legendre rule:
/// $$\int_{-1}^{1} f(x)\\,dx \approx \sum_{i=1}^n w_i f(x_i).$$
///
/// For an interval $[a, b]$, evaluate $f$ at $\frac{a+b}{2} + \frac{b-a}{2} x_i$
/// and multiply the sum by $\frac{b-a}{2}$.
///
/// The nodes are exactly symmetric about 0. The cost is $O(n)$: values come
/// from tables for $n \le 100$ and from Bogaert's asymptotic formula above.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    (0..n).map(|i| legendre_node(n, i)).unzip()
}

/// Nodes and weights of the $n$-point Gauss-Hermite rule, for the weight
/// function $e^{-x^2}$:
/// $$\int_{-\infty}^{\infty} f(x)\\,e^{-x^2}\\,dx \approx \sum_{i=1}^n w_i f(x_i).$$
///
/// The nodes are exactly symmetric about 0. For large $n$, the outermost
/// weights underflow to 0. The cost is $O(n^2)$.
///
/// ```
/// // E[X²] = 1 for a standard normal X: substitute x = √2·t.
/// let (nodes, weights) = integrate::nodes::gauss_hermite(5);
/// let sum: f64 = nodes.iter().zip(&weights).map(|(t, w)| w * 2.0 * t * t).sum();
/// assert!((sum / std::f64::consts::PI.sqrt() - 1.0).abs() < 1e-14);
/// ```
pub fn gauss_hermite(n: usize) -> (Vec<f64>, Vec<f64>) {
    roots_hermite(n)
}

/// Nodes and weights of the $n$-point Gauss-Laguerre rule, for the weight
/// function $e^{-x}$:
/// $$\int_0^{\infty} f(x)\\,e^{-x}\\,dx \approx \sum_{i=1}^n w_i f(x_i).$$
///
/// For large $n$, the weights of the largest nodes underflow to 0. The cost is
/// $O(n^2)$.
pub fn gauss_laguerre(n: usize) -> (Vec<f64>, Vec<f64>) {
    roots_laguerre(n)
}

/// Nodes and weights of the $n$-point Gauss-Chebyshev rule of the first kind,
/// for the weight function $1/\sqrt{1-x^2}$:
/// $$\int_{-1}^{1} \frac{f(x)}{\sqrt{1-x^2}}\\,dx \approx \sum_{i=1}^n w_i f(x_i).$$
///
/// The nodes are exactly symmetric about 0, and every weight is $\pi/n$.
pub fn gauss_chebyshev1(n: usize) -> (Vec<f64>, Vec<f64>) {
    roots_first_kind_chebyshev(n)
}

/// Nodes and weights of the $n$-point Gauss-Chebyshev rule of the second kind,
/// for the weight function $\sqrt{1-x^2}$:
/// $$\int_{-1}^{1} f(x)\sqrt{1-x^2}\\,dx \approx \sum_{i=1}^n w_i f(x_i).$$
///
/// The nodes are exactly symmetric about 0.
pub fn gauss_chebyshev2(n: usize) -> (Vec<f64>, Vec<f64>) {
    roots_second_kind_chebyshev(n)
}
