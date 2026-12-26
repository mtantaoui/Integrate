//! Tanh-sinh quadrature, re-exported by
//! [`adaptive_quadrature`](crate::adaptive_quadrature).

use std::{f64::consts::PI, marker::PhantomData};

use num::Float;

use crate::{
    adaptive_quadrature::{AdaptiveResult, AdaptiveStatus},
    error::IntegrateError,
    utils::integrand::to_float,
};

/// Largest `max_level`. The rule then has about 50,000 nodes in `f64`.
const MAX_LEVEL: usize = 12;

/// Convergence is not trusted before this level: with fewer points, two sums
/// can agree by accident.
const FIRST_CHECK: usize = 2;

/// Level from which the computation stops when the part next to a limit
/// dominates the error. At lower levels, a smaller step still gets much closer
/// to the limit.
const FIRST_EDGE_CHECK: usize = 4;

/// A node, as a fraction of the interval.
#[derive(Debug, Clone, Copy)]
struct Node {
    /// Distance to the nearest limit, at most 1/2.
    distance: f64,
    weight: f64,
}

impl Node {
    /// $x = 1 / (1 + e^{\pi \sinh t})$, and its derivative.
    fn new(t: f64) -> Self {
        let e = (-PI * t.sinh()).exp();
        let distance = e / (1.0 + e);
        Self {
            distance,
            weight: PI * t.cosh() * distance / (1.0 + e),
        }
    }
}

/// Outermost evaluated node on one side, with the absolute value of `f` there.
#[derive(Clone, Copy)]
struct Edge {
    node: Node,
    f: f64,
}

impl Edge {
    fn term(&self) -> f64 {
        self.node.weight * self.f
    }

    /// Estimate of the integral beyond the node, for an interval of length 1.
    fn rest(&self, f_center: f64) -> f64 {
        // If f grows like d^-p, for a distance d to the limit, the integral from
        // 0 to d is d f(d) / (1 - p).
        let p = (self.f / f_center).ln() / (0.5 / self.node.distance).ln();
        let rest = 2.0 * self.node.distance * self.f / (1.0 - p.max(0.0));
        // In the variable t, the integrand decreases at least as fast as e^-t,
        // unless the integral diverges or nearly does. The integral of the rest
        // is then at most the value at the node. This is also used if p is NaN
        // or at least 1.
        if rest >= 0.0 {
            rest.min(self.term())
        } else {
            self.term()
        }
    }
}

/// Tanh-sinh (double exponential) rule for $\int_a^b f(x)\\,dx$, for integrands
/// that are singular at a limit.
///
/// The substitution $x = \tanh(\frac{\pi}{2} \sinh t)$, scaled to $[a, b]$,
/// moves the limits to infinity, where the new integrand decreases extremely
/// fast. The trapezoidal rule is then very accurate, even if $f$ is infinite at
/// $a$ or $b$. The step is halved at each level, and the previous points are
/// reused, until the result is accurate enough.
///
/// The nodes of all levels are computed once, by [`new`](Self::new).
///
/// ```
/// use integrate::adaptive_quadrature::{AdaptiveStatus, TanhSinh};
///
/// let rule = TanhSinh::<f64>::new(10)?;
///
/// // ∫₀¹ ln(x)/√x dx = -4
/// let result = rule.integrate(|x| x.ln() / x.sqrt(), 0.0, 1.0, 1e-12);
/// assert_eq!(result.status, AdaptiveStatus::Converged);
/// assert!((result.value + 4.0).abs() < 1e-11);
/// # Ok::<(), integrate::IntegrateError>(())
/// ```
///
/// # Singularities at a limit other than 0
///
/// Close to 1, floating-point numbers are too far apart to describe the
/// singularity of $1/\sqrt{1 - x}$: [`integrate`](Self::integrate) is only
/// accurate to about 1e-8 there. Use
/// [`integrate_with_distances`](Self::integrate_with_distances), which also
/// gives the distances to the limits, without cancellation. If the integrand
/// cannot use them, prefer
/// [`adaptive_gauss_kronrod`](crate::adaptive_quadrature::adaptive_gauss_kronrod).
///
/// ```
/// use integrate::adaptive_quadrature::{AdaptiveStatus, TanhSinh};
///
/// let rule = TanhSinh::<f64>::new(10)?;
///
/// // ∫₀¹ 1/√(1-x) dx = 2
/// let result = rule.integrate(|x| 1.0 / (1.0 - x).sqrt(), 0.0, 1.0, 1e-12);
/// assert_eq!(result.status, AdaptiveStatus::RoundOff);
///
/// let f = |_x: f64, _from_0: f64, to_1: f64| 1.0 / to_1.sqrt();
/// let result = rule.integrate_with_distances(f, 0.0, 1.0, 1e-12);
/// assert_eq!(result.status, AdaptiveStatus::Converged);
/// assert!((result.value - 2.0).abs() < 1e-13);
/// # Ok::<(), integrate::IntegrateError>(())
/// ```
///
/// # Limitations
///
/// - A singularity, a corner or a jump inside the interval makes the method
///   slow. Split the integral there.
/// - The limits must be finite. For infinite limits, use
///   [`adaptive_gauss_kronrod`](crate::adaptive_quadrature::adaptive_gauss_kronrod).
/// - The number of levels used depends on the integrand, so the result is not a
///   smooth function of its parameters.
#[derive(Debug, Clone)]
pub struct TanhSinh<F> {
    /// For each level, the nodes on one side that are not in the previous
    /// levels, from the center outwards. The center itself is not included.
    levels: Vec<Vec<Node>>,
    float: PhantomData<F>,
}

impl<F: Float> TanhSinh<F> {
    /// Computes the nodes and weights up to `max_level`.
    ///
    /// The step is $2^{-k}$ at level $k$, so each level doubles the number of
    /// points: in `f64`, there are at most about 200 at level 4, 800 at level 6
    /// and 12,500 at level 10. A value of 10 is suitable for most integrands.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidOrder`] if `max_level` is not between 1
    /// and 12.
    pub fn new(max_level: usize) -> Result<Self, IntegrateError> {
        if !(1..=MAX_LEVEL).contains(&max_level) {
            return Err(IntegrateError::InvalidOrder);
        }
        let smallest = F::min_positive_value().to_f64().unwrap();
        let levels = (0..=max_level)
            .map(|level| {
                let step = 0.5_f64.powi(level as i32);
                // Level 0 has every multiple of the step, the others the odd ones.
                let stride = if level == 0 { 1 } else { 2 };
                (1..)
                    .step_by(stride)
                    .map(|i: u32| Node::new(f64::from(i) * step))
                    .take_while(|node| node.distance >= smallest)
                    .collect()
            })
            .collect();
        Ok(Self {
            levels,
            float: PhantomData,
        })
    }

    /// Approximates $\int_a^b f(x)\\,dx$ with a relative error of about
    /// `rel_tol`.
    ///
    /// `f` is not evaluated at the limits (unless there is no floating-point
    /// number between them): points that round to a limit are left out, and the
    /// error estimate takes this into account. Next to a strong singularity at a
    /// limit other than 0, the estimate can still be several times too small.
    ///
    /// If $a > b$, the result is $-\int_b^a f(x)\\,dx$; if $a = b$, it is 0 and
    /// `f` is not evaluated. The status is:
    ///
    /// - [`Converged`](AdaptiveStatus::Converged) if the estimated error is at
    ///   most `rel_tol` times the absolute value of the result;
    /// - [`MaxSubdivisions`](AdaptiveStatus::MaxSubdivisions) if the last level
    ///   is not accurate enough;
    /// - [`RoundOff`](AdaptiveStatus::RoundOff) if round-off, or the points left
    ///   out next to a limit, prevent a smaller error. This also happens if the
    ///   integral is 0, as the tolerance is relative;
    /// - [`Divergent`](AdaptiveStatus::Divergent) if the points next to a limit
    ///   still contribute much to the result;
    /// - [`NonFinite`](AdaptiveStatus::NonFinite) if `f` returned NaN or an
    ///   infinite value;
    /// - [`InvalidInput`](AdaptiveStatus::InvalidInput) if a limit is infinite
    ///   or NaN, or `rel_tol` is negative or NaN.
    pub fn integrate(&self, f: impl Fn(F) -> F, a: F, b: F, rel_tol: f64) -> AdaptiveResult<F> {
        self.apply(|x, _, _| f(x), a, b, rel_tol, false)
    }

    /// Same as [`integrate`](Self::integrate) for an integrand
    /// `f(x, |x - a|, |b - x|)`.
    ///
    /// Both distances are accurate and positive however close `x` is to a limit,
    /// while `x` itself can round to the limit. Compute the singular part of the
    /// integrand from the distance. If $a > b$, the distances are still to `a`
    /// and to `b`, in this order.
    pub fn integrate_with_distances(
        &self,
        f: impl Fn(F, F, F) -> F,
        a: F,
        b: F,
        rel_tol: f64,
    ) -> AdaptiveResult<F> {
        self.apply(f, a, b, rel_tol, true)
    }

    fn apply(
        &self,
        f: impl Fn(F, F, F) -> F,
        a: F,
        b: F,
        rel_tol: f64,
        limits_allowed: bool,
    ) -> AdaptiveResult<F> {
        let result = |value: f64, error: f64, n_evals, status| AdaptiveResult {
            value: to_float(value),
            abs_err: to_float(error),
            n_evals,
            status,
        };
        if !(a.is_finite() && b.is_finite() && rel_tol >= 0.0) {
            return result(f64::NAN, f64::NAN, 0, AdaptiveStatus::InvalidInput);
        }
        if a == b {
            return result(0.0, 0.0, 0, AdaptiveStatus::Converged);
        }

        let (low, high) = (a.min(b), a.max(b));
        let to_f64 = |x: F| x.to_f64().unwrap();
        // The width itself could overflow.
        let half = 0.5 * to_f64(high) - 0.5 * to_f64(low);
        let sign = if a > b { -1.0 } else { 1.0 };
        let evaluate = |x: F, from_low: F, to_high: F| {
            to_f64(if a > b {
                f(x, to_high, from_low)
            } else {
                f(x, from_low, to_high)
            })
        };

        let center = Node::new(0.0);
        let middle = to_float(0.5 * to_f64(low) + 0.5 * to_f64(high));
        let f_center = evaluate(middle, to_float(half), to_float(half));
        let term = center.weight * f_center;
        let mut n_evals = 1;
        // Sums of the terms and of their absolute values.
        let (mut sum, mut abs_sum) = (term, term.abs());
        let mut edges = [Edge {
            node: center,
            f: f_center.abs(),
        }; 2];

        let mut previous = 0.0;
        let last = self.levels.len() - 1;
        for (level, nodes) in self.levels.iter().enumerate() {
            let mut sides = [0.0; 2];
            for (side, (total, edge)) in sides.iter_mut().zip(&mut edges).enumerate() {
                for node in nodes {
                    let near = 2.0 * node.distance * half;
                    let far = to_float(2.0 * half - near);
                    let near_float: F = to_float(near);
                    let x: F = if side == 0 {
                        to_float(to_f64(low) + near)
                    } else {
                        to_float(to_f64(high) - near)
                    };
                    let at_limit = x <= low || x >= high;
                    if near_float == F::zero() || (at_limit && !limits_allowed) {
                        // The next nodes are even closer to the limit.
                        break;
                    }
                    let value = if side == 0 {
                        evaluate(x, near_float, far)
                    } else {
                        evaluate(x, far, near_float)
                    };
                    n_evals += 1;
                    let term = node.weight * value;
                    *total += term;
                    abs_sum += term.abs();
                    if node.distance < edge.node.distance {
                        *edge = Edge {
                            node: *node,
                            f: value.abs(),
                        };
                    }
                }
            }
            // Added at the end, so that an odd integrand cancels exactly.
            sum += sides[0] + sides[1];

            // Times the step and the width, which could overflow.
            let step = 0.5_f64.powi(level as i32);
            let scaled = |sum: f64| 2.0 * step * sum * half;
            let (value, abs) = (scaled(sum), scaled(abs_sum));
            if !(value.is_finite() && abs.is_finite()) {
                return result(f64::NAN, f64::NAN, n_evals, AdaptiveStatus::NonFinite);
            }
            let difference = (value - previous).abs();
            previous = value;
            if level < FIRST_CHECK.min(last) {
                continue;
            }

            let rest: f64 = edges.iter().map(|edge| edge.rest(f_center.abs())).sum();
            let edge_error = 2.0 * rest * half;
            let round_off = 10.0 * F::epsilon().to_f64().unwrap() * abs;
            let error = (difference + edge_error).max(round_off);

            // On a very short interval, the outermost nodes are not close to the
            // limits, and their terms say nothing about convergence.
            let near_limits: f64 = edges
                .iter()
                .filter(|edge| edge.node.distance < 0.01)
                .map(|edge| 2.0 * edge.term() * half)
                .sum();
            let edge_check = level >= FIRST_EDGE_CHECK || level == last;

            let status = if error <= rel_tol * value.abs() {
                AdaptiveStatus::Converged
            } else if edge_check && near_limits > 0.1 * abs {
                AdaptiveStatus::Divergent
            } else if difference <= round_off || (edge_check && difference <= edge_error) {
                AdaptiveStatus::RoundOff
            } else if level == last {
                AdaptiveStatus::MaxSubdivisions
            } else {
                continue;
            };
            return result(sign * value, error, n_evals, status);
        }
        unreachable!("the last level always returns")
    }
}
