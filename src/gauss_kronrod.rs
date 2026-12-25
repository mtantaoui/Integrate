//! Gauss-Kronrod quadrature for numerical integration.
//!
//! The $(2n+1)$-point Gauss-Kronrod rule extends an $n$-point Gauss-Legendre
//! rule by adding $n+1$ optimally placed Kronrod points. This gives both a
//! high-accuracy integral and an error estimate for the cost of $2n+1$
//! function evaluations.
//!
//! The nodes and weights are the tables of
//! [QUADPACK](https://www.netlib.org/quadpack/), for the six sizes listed in
//! [`KronrodPoints`].

use num::Float;

use crate::utils::{
    checkers::check_limits,
    integrand::{to_float, Integrand, Scalar},
    kronrod::{KronrodTable, G10K21, G15K31, G20K41, G25K51, G30K61, G7K15},
};

/// Size of a Gauss-Kronrod rule: `G7K15` is the 15-point Kronrod rule with an
/// embedded 7-point Gauss rule, and so on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum KronrodPoints {
    /// 15 points; exact for polynomials of degree up to 23.
    G7K15,
    /// 21 points; exact for polynomials of degree up to 31.
    G10K21,
    /// 31 points; exact for polynomials of degree up to 47.
    G15K31,
    /// 41 points; exact for polynomials of degree up to 61.
    G20K41,
    /// 51 points; exact for polynomials of degree up to 77.
    G25K51,
    /// 61 points; exact for polynomials of degree up to 91.
    G30K61,
}

impl KronrodPoints {
    pub(crate) fn table(self) -> &'static KronrodTable {
        match self {
            KronrodPoints::G7K15 => &G7K15,
            KronrodPoints::G10K21 => &G10K21,
            KronrodPoints::G15K31 => &G15K31,
            KronrodPoints::G20K41 => &G20K41,
            KronrodPoints::G25K51 => &G25K51,
            KronrodPoints::G30K61 => &G30K61,
        }
    }
}

/// Approximates $\int_a^b f(x)\\,dx$ using a Gauss-Kronrod rule.
///
/// The Kronrod result and the result of its embedded Gauss rule are computed
/// from the same function evaluations, and their difference gives the error
/// estimate.
///
/// To evaluate many integrals, or to get NaN instead of a panic on invalid
/// limits, use [`GaussKronrod`](crate::rules::GaussKronrod).
///
/// # Parameters
///
/// * `func` — Integrand $f$; a single-variable function.
/// * `lower_limit` — Lower limit of integration $a$.
/// * `upper_limit` — Upper limit of integration $b$.
/// * `points` — Size of the rule.
///
/// # Returns
///
/// `(integral, error)`, where `error` is `|Kronrod − Gauss|`. For smooth
/// integrands it usually overestimates the error of `integral` by far.
///
/// # Panics
///
/// Panics if either limit is infinite or NaN, or `lower_limit > upper_limit`.
///
/// # Examples
///
/// ```
/// use integrate::gauss_kronrod::{gauss_kronrod_rule, KronrodPoints};
///
/// let f = |x: f64| x.exp();
/// let (integral, error) = gauss_kronrod_rule(f, 0.0, 1.0, KronrodPoints::G7K15);
///
/// let exact = std::f64::consts::E - 1.0;
/// assert!((integral - exact).abs() < 1e-12);
/// assert!(error < 1e-12);
/// ```
///
/// # Resources
///
/// * [QUADPACK](https://en.wikipedia.org/wiki/QUADPACK)
pub fn gauss_kronrod_rule<Func, F>(
    func: Func,
    lower_limit: F,
    upper_limit: F,
    points: KronrodPoints,
) -> (F, F)
where
    F: Float,
    Func: Fn(F) -> F,
{
    gauss_kronrod(&mut Scalar(func), lower_limit, upper_limit, points)
}

/// Shared by [`gauss_kronrod_rule`] and its batch variant.
pub(crate) fn gauss_kronrod<F: Float>(
    f: &mut impl Integrand<F>,
    a: F,
    b: F,
    points: KronrodPoints,
) -> (F, F) {
    check_limits(a, b);
    let table = points.table();
    kronrod_interval(
        f,
        table.len(),
        |j| to_float(table.node(j)),
        |j| table.weights(j),
        a,
        b,
    )
}

/// Applies a Kronrod rule given on $[-1, 1]$ to $[a, b]$. `weights` returns the
/// Kronrod and the Gauss weight of a node. Returns `(integral, |Kronrod − Gauss|)`.
pub(crate) fn kronrod_interval<F: Float>(
    f: &mut impl Integrand<F>,
    len: usize,
    node: impl Fn(usize) -> F,
    weights: impl Fn(usize) -> [f64; 2],
    a: F,
    b: F,
) -> (F, F) {
    let two = F::one() + F::one();
    let c = (b - a) / two;
    let d = (b + a) / two;
    let [kronrod, gauss] = f.weighted_sums(len, |j| c * node(j) + d, weights);
    let c = c.to_f64().unwrap();
    (
        to_float(c * kronrod),
        to_float((c * (kronrod - gauss)).abs()),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPSILON: f64 = 1e-10;

    #[test]
    fn test_exp() {
        // ∫₀¹ eˣ dx = e - 1
        let (integral, error) =
            gauss_kronrod_rule(|x: f64| x.exp(), 0.0, 1.0, KronrodPoints::G7K15);
        let exact = std::f64::consts::E - 1.0;
        assert!(
            (integral - exact).abs() < EPSILON,
            "integral={integral}, exact={exact}"
        );
        assert!(error < EPSILON);
    }

    #[test]
    fn test_polynomial() {
        // ∫₀¹ x² dx = 1/3
        let (integral, _) = gauss_kronrod_rule(|x: f64| x * x, 0.0, 1.0, KronrodPoints::G7K15);
        assert!((integral - 1.0 / 3.0).abs() < EPSILON);
    }

    #[test]
    fn test_sin() {
        // ∫₀^π sin(x) dx = 2
        let (integral, error) = gauss_kronrod_rule(
            |x: f64| x.sin(),
            0.0,
            std::f64::consts::PI,
            KronrodPoints::G7K15,
        );
        assert!((integral - 2.0).abs() < EPSILON, "integral={integral}");
        assert!(error < EPSILON);
    }

    #[test]
    fn test_symmetric_interval() {
        // ∫₋₁¹ x³ dx = 0  (odd integrand)
        let (integral, _) = gauss_kronrod_rule(|x: f64| x.powi(3), -1.0, 1.0, KronrodPoints::G7K15);
        assert!(integral.abs() < EPSILON);
    }

    #[test]
    fn test_f32_input() {
        let (integral, _): (f32, f32) =
            gauss_kronrod_rule(|x| x * x, 0.0, 1.0, KronrodPoints::G7K15);
        assert!((integral - 1.0 / 3.0).abs() < 1e-6);
    }

    #[test]
    #[should_panic(expected = "integration limits a and b can't be infinite")]
    fn test_infinite_limit() {
        let _ = gauss_kronrod_rule(|x: f64| x, f64::NEG_INFINITY, 1.0, KronrodPoints::G7K15);
    }

    #[test]
    #[should_panic(expected = "integration limits a and b can't be NaN")]
    fn test_nan_limit() {
        let _ = gauss_kronrod_rule(|x: f64| x, 0.0, f64::NAN, KronrodPoints::G7K15);
    }

    #[test]
    #[should_panic(expected = "lower_limit must not exceed upper_limit")]
    fn test_inverted_limits() {
        let _ = gauss_kronrod_rule(|x: f64| x, 1.0, 0.0, KronrodPoints::G7K15);
    }
}
