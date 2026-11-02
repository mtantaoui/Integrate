use std::{fmt::Debug, ops::AddAssign};

use num::Float;

/// A family of polynomials that are mutually orthogonal with respect to a
/// weight function on a given interval.
///
/// Implemented by the Chebyshev polynomials, whose zeros have closed forms.
/// (Hermite and Laguerre zeros are computed numerically, see
/// [`super::polynomial_roots`].)
pub trait OrthogonalPolynomial<F: Float + Debug + AddAssign> {
    /// Creates a polynomial of the given `degree`.
    fn new(degree: usize) -> Self;

    /// Evaluates the polynomial at `x` using the three-term recurrence relation.
    #[cfg_attr(not(test), allow(dead_code))]
    fn eval(&self, x: F) -> F;

    /// Returns the zeros of the polynomial.
    ///
    /// The zeros serve as the quadrature nodes for the corresponding Gaussian
    /// rule.
    fn zeros(&self) -> Vec<F>;
}
