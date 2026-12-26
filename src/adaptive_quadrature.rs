//! Adaptive quadrature for numerical integration.
//!
//! Unlike fixed-step methods, adaptive quadrature automatically refines the
//! step size in regions where the integrand varies rapidly, achieving a
//! user-specified tolerance with fewer function evaluations.
//!
//! | Function | Use it for |
//! |---|---|
//! | [`adaptive_gauss_kronrod`] | most integrands, including singular ones at a limit, and infinite intervals |
//! | [`TanhSinh`] | singular integrands at a limit, to nearly full accuracy |
//! | [`adaptive_simpson_method`] | low accuracy, simple integrands |
//!
//! The points depend on the integrand, so the results are not smooth functions
//! of its parameters. Inside a gradient-based optimizer, use the fixed rules in
//! [`rules`](crate::rules).

use std::{
    fmt,
    ops::{AddAssign, MulAssign},
};

use num::Float;

use crate::{
    error::IntegrateError,
    gauss_kronrod::KronrodPoints,
    utils::{
        adaptive_simpson::{simpson_rule_update, SubInterval},
        integrand::to_float,
        qags::{self, Domain},
    },
};

pub use crate::tanh_sinh::TanhSinh;

/// Settings of [`adaptive_gauss_kronrod`].
///
/// The computation stops when the estimated error is at most
/// $\max(\texttt{abs\\_tol}, \texttt{rel\\_tol} \cdot |\text{value}|)$.
///
/// ```
/// use integrate::adaptive_quadrature::AdaptiveOptions;
///
/// let options = AdaptiveOptions {
///     rel_tol: 1e-6,
///     ..AdaptiveOptions::default()
/// };
/// assert_eq!(options.max_subdivisions, 50);
/// ```
#[derive(Debug, Clone)]
pub struct AdaptiveOptions {
    /// Absolute error to reach. The default is `1e-10`.
    pub abs_tol: f64,
    /// Relative error to reach. The default is `1e-10`, which is too small for
    /// an `f32` integrand: use at least `1e-5` there.
    pub rel_tol: f64,
    /// Largest number of subintervals. The default is 50.
    pub max_subdivisions: usize,
    /// Rule applied to each subinterval. The default is
    /// [`G10K21`](KronrodPoints::G10K21). A larger rule can be better for an
    /// oscillating integrand.
    pub rule: KronrodPoints,
}

impl Default for AdaptiveOptions {
    fn default() -> Self {
        Self {
            abs_tol: 1e-10,
            rel_tol: 1e-10,
            max_subdivisions: 50,
            rule: KronrodPoints::G10K21,
        }
    }
}

/// Why [`adaptive_gauss_kronrod`] or [`TanhSinh`] stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AdaptiveStatus {
    /// The estimated error meets the tolerance.
    Converged,
    /// The largest number of subintervals, or the last level of [`TanhSinh`],
    /// was reached first.
    MaxSubdivisions,
    /// Round-off prevents a smaller error, or no subinterval can be split any
    /// further. This also happens at a singularity inside the interval.
    RoundOff,
    /// The integral is probably divergent, or converges too slowly.
    Divergent,
    /// The integrand returned NaN or an infinite value, or values too large to
    /// be added.
    NonFinite,
    /// A limit is NaN, both limits are the same infinity, a tolerance is
    /// negative or NaN, or `max_subdivisions` is 0. For [`TanhSinh`], also if a
    /// limit is infinite.
    InvalidInput,
}

/// Result of [`adaptive_gauss_kronrod`] or [`TanhSinh`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct AdaptiveResult<F> {
    /// The integral, or the best estimate if the method did not converge. NaN
    /// for [`NonFinite`](AdaptiveStatus::NonFinite) and
    /// [`InvalidInput`](AdaptiveStatus::InvalidInput).
    pub value: F,
    /// Estimate of the absolute error. It is usually larger than the true
    /// error, but this is not guaranteed.
    pub abs_err: F,
    /// Number of points at which the integrand was evaluated.
    pub n_evals: usize,
    /// Why the method stopped.
    pub status: AdaptiveStatus,
}

/// Approximates $\int_a^b f(x)\\,dx$ with QUADPACK's adaptive methods QAGS and
/// QAGI. The limits can be infinite.
///
/// The interval with the largest error is split in two, again and again, and a
/// Gauss-Kronrod rule is applied to each part. The sequence of estimates is
/// extrapolated, which makes the method efficient for integrands with a
/// singularity at a limit, such as $\ln x$ or $1/\sqrt x$ at 0. The integrand is
/// not evaluated at the limits.
///
/// If $a > b$, the result is $-\int_b^a f(x)\\,dx$; if $a = b$, it is 0 and `f`
/// is not evaluated. The function does not panic unless `f` does: check
/// [`status`](AdaptiveResult::status) to know if the result can be used.
///
/// # Infinite limits
///
/// An infinite interval is mapped to $(0, 1]$:
///
/// | Interval | Integrand |
/// |---|---|
/// | $[a, \infty)$ | $f(a + (1-t)/t)\\,/\\,t^2$ |
/// | $(-\infty, b]$ | $f(b - (1-t)/t)\\,/\\,t^2$ |
/// | $(-\infty, \infty)$ | $(f(x) + f(-x))\\,/\\,t^2$ with $x = (1-t)/t$ |
///
/// - This works best if $f$ varies on a scale of about 1, close to the finite
///   limit, or to 0 for the whole line. **A narrow peak far from there can be
///   missed**, and the result is then wrong with the status
///   [`Converged`](AdaptiveStatus::Converged). Shift and scale the variable
///   first: for a peak of width $s$ at $m$, integrate $s\\,f(m + s u)$ over $u$.
/// - On the whole line, the odd part of $f$ cancels, so a divergent integral
///   such as $\int x\\,dx$ gives 0.
///
/// ```
/// use integrate::adaptive_quadrature::{adaptive_gauss_kronrod, AdaptiveOptions};
///
/// // ∫ e^(-((x - 100) / 3)²) dx = 3√π, with x = 100 + 3u
/// let f = |x: f64| (-((x - 100.0) / 3.0).powi(2)).exp();
/// let (m, s) = (100.0, 3.0);
/// let result = adaptive_gauss_kronrod(
///     |u| s * f(m + s * u),
///     f64::NEG_INFINITY,
///     f64::INFINITY,
///     &AdaptiveOptions::default(),
/// );
/// assert!((result.value - 3.0 * std::f64::consts::PI.sqrt()).abs() < 1e-9);
/// ```
///
/// # Limitations
///
/// - A singularity inside the interval makes the method slow or inaccurate.
///   Split the integral there. This is also necessary where `f` is undefined:
///   $\sin(x)/x$ on $[-1, 1]$ gives [`NonFinite`](AdaptiveStatus::NonFinite),
///   because the first node is 0.
/// - A singularity at a limit that is large compared with the length of the
///   interval costs accuracy, because $b - x$ loses digits when $x$ is close to
///   $b$: the relative error for $1/\sqrt{b - x}$ is about 1e-13 on $[0, 1]$,
///   but 1e-8 on $[10^6, 10^6 + 1]$. Use
///   [`TanhSinh::integrate_with_distances`] there.
///
/// # Examples
///
/// ```
/// use integrate::adaptive_quadrature::{
///     adaptive_gauss_kronrod, AdaptiveOptions, AdaptiveStatus,
/// };
///
/// // ∫₀¹ ln(x) dx = -1
/// let result = adaptive_gauss_kronrod(f64::ln, 0.0, 1.0, &AdaptiveOptions::default());
/// assert_eq!(result.status, AdaptiveStatus::Converged);
/// assert!((result.value + 1.0).abs() < 1e-10);
/// ```
pub fn adaptive_gauss_kronrod<F: Float>(
    f: impl Fn(F) -> F,
    a: F,
    b: F,
    options: &AdaptiveOptions,
) -> AdaptiveResult<F> {
    adaptive(
        |xs: &mut [F]| xs.iter_mut().for_each(|x| *x = f(*x)),
        a,
        b,
        options,
    )
}

/// Shared by [`adaptive_gauss_kronrod`] and its batch variant.
pub(crate) fn adaptive<F: Float>(
    mut f: impl FnMut(&mut [F]),
    a: F,
    b: F,
    options: &AdaptiveOptions,
) -> AdaptiveResult<F> {
    let without_evaluation = |value, status| AdaptiveResult {
        value,
        abs_err: value,
        n_evals: 0,
        status,
    };
    let valid = !(a.is_nan() || b.is_nan())
        && (a != b || a.is_finite())
        && options.abs_tol >= 0.0
        && options.rel_tol >= 0.0
        && options.max_subdivisions > 0;
    if !valid {
        return without_evaluation(F::nan(), AdaptiveStatus::InvalidInput);
    }
    if a == b {
        return without_evaluation(F::zero(), AdaptiveStatus::Converged);
    }

    let to_f64 = |x: F| x.to_f64().expect("failed to convert limit to f64");
    let (low, high) = (to_f64(a.min(b)), to_f64(a.max(b)));
    let domain = match (low.is_finite(), high.is_finite()) {
        (true, true) => Domain::Finite(low, high),
        (true, false) => Domain::From(low),
        (false, true) => Domain::UpTo(high),
        (false, false) => Domain::Whole,
    };
    let outcome = qags::integrate(&mut f, domain, options);
    let value = to_float::<F>(outcome.value);
    AdaptiveResult {
        value: if a < b { value } else { -value },
        abs_err: to_float(outcome.error),
        n_evals: outcome.n_evals,
        status: outcome.status,
    }
}

/// Numerically integrates $f$ over $[a, b]$ using the adaptive Simpson method.
///
/// Starting at the left endpoint $a$, the algorithm finds the minimum power of 2, $m$,
/// such that the difference between the single-interval Simpson estimate and the
/// composite (two sub-subintervals) Simpson estimate on $\left[a,\\, a+\frac{b-a}{2^m}\right]$
/// is less than the pro-rated tolerance:
///
/// $$2 \cdot \texttt{tolerance} \cdot \frac{\text{length of subinterval}}{b - a}$$
///
/// The process then repeats for the remaining interval $\left[a + \frac{b-a}{2^m},\\, b\right]$,
/// advancing until the right endpoint $b$ is reached.  The integral is the sum of the
/// accepted subinterval estimates.
///
/// # Parameters
///
///  * `func` — Integrand $f$; a single-variable function.
///  * `lower_limit` — Lower limit of integration $a$.
///  * `upper_limit` — Upper limit of integration $b$. If $a > b$, the result is
///    $-\int_b^a f(x)\\,dx$; if $a = b$, it is 0 and `func` is not evaluated.
///  * `min_h` — Minimum allowed subinterval length; must be a positive finite float.
///  * `tolerance` — Desired absolute error bound; must be a positive finite float.
///
/// # Use in optimizers
///
/// The points depend on the integrand, so the result is not a smooth function of the
/// parameters of $f$: it jumps when the subdivision changes. Inside a gradient-based
/// optimizer, use a fixed rule such as [`GaussLegendre`](crate::rules::GaussLegendre).
///
/// # Panics
///
/// - Panics if `min_h` is zero, negative, infinite, or NaN.
/// - Panics if `tolerance` is zero, negative, infinite, or NaN.
///
/// # Errors
///
/// - Returns [`IntegrateError::InvalidLimits`] if a limit is infinite or NaN.
/// - Returns [`IntegrateError::ToleranceNotReached`] if a subinterval of length `min_h` is reached
///   before the tolerance is satisfied, or if a subinterval cannot be halved any further in the
///   floating-point type. This typically means the integrand has a singularity or varies too
///   rapidly — try increasing `tolerance` or decreasing `min_h`.
///
/// # Examples
/// ```
/// use integrate::adaptive_quadrature::adaptive_simpson_method;
///
///
/// let f = |x: f64| x.exp();
///
/// let a = 0.0;
/// let b = 1.0;
///
/// let tolerance = 10.0e-6;
/// let min_h = 10.0e-3;
///
///
/// let result = adaptive_simpson_method(f, a, b, min_h, tolerance);
///
///
/// match result{
///     Ok(res)=>{println!("{}", res)}
///     Err(err)=>{println!("{}", err)}
/// };
///
/// ```
pub fn adaptive_simpson_method<Func, F: Float + MulAssign + AddAssign + fmt::Debug>(
    func: Func,
    lower_limit: F,
    upper_limit: F,
    min_h: F,
    tolerance: F,
) -> Result<F, IntegrateError>
where
    Func: Fn(F) -> F,
{
    assert!(
        min_h > F::zero() && min_h.is_finite(),
        "min_h must be positive and finite"
    );
    assert!(
        tolerance > F::zero() && tolerance.is_finite(),
        "tolerance must be positive and finite"
    );
    if !(lower_limit.is_finite() && upper_limit.is_finite()) {
        return Err(IntegrateError::InvalidLimits);
    }

    if lower_limit == upper_limit {
        Ok(F::zero())
    } else if lower_limit < upper_limit {
        integrate_ascending(func, lower_limit, upper_limit, min_h, tolerance)
    } else {
        integrate_ascending(func, upper_limit, lower_limit, min_h, tolerance).map(|value| -value)
    }
}

/// [`adaptive_simpson_method`] for valid arguments and `lower_limit < upper_limit`.
fn integrate_ascending<Func, F: Float + MulAssign + AddAssign + fmt::Debug>(
    func: Func,
    lower_limit: F,
    upper_limit: F,
    min_h: F,
    tolerance: F,
) -> Result<F, IntegrateError>
where
    Func: Fn(F) -> F,
{
    let two = F::one() + F::one();

    let mut integral: F = F::zero();
    let epsilon_density = two * tolerance / (upper_limit - lower_limit);

    // Create the initial level, with lower_limit = a, upper_limit = b,
    // and f(x) evaluated at a, b, and (a + b) / 2.

    let interval: SubInterval<F> = SubInterval {
        upper_limit,
        lower_limit,
        function: [
            func(lower_limit),
            F::nan(),
            func((lower_limit + upper_limit) / two),
            F::nan(),
            func(upper_limit),
        ],
        interval: None,
    };

    let mut pinterval = Box::new(interval);

    // Calculate the tolerance for the current interval.
    // calculate the single subinterval Simpson rule,
    // and the two subintervals composite Simpson rule.

    let mut epsilon = epsilon_density * (upper_limit - lower_limit);
    let (mut s1, mut s2) = simpson_rule_update(&func, &mut pinterval);

    let mut qinterval: SubInterval<F>;

    while pinterval.upper_limit - pinterval.lower_limit > min_h {
        if (s1 - s2).abs() < epsilon {
            // If the two estimates are close, then increment the
            // integral and if we are not at the right end, set the
            // left end of the new interval to the right end of the
            // old interval and the right end of the new interval
            // remains the same (as the previous right end for this
            // interval.

            integral += s2;

            if pinterval.interval.is_none() {
                return Ok(integral);
            }

            // Move to the next interval
            qinterval = *pinterval.interval.take().unwrap();
            qinterval.lower_limit = pinterval.upper_limit;
            qinterval.function[0] = qinterval.function[2];
            qinterval.function[2] = qinterval.function[3];

            pinterval = Box::new(qinterval);
        } else {
            // If the two estimates are not close, then create a new
            // interval with same left end point and right end point
            // at the midpoint of the current interval.

            let lower_limit = pinterval.lower_limit;
            let midpoint = (pinterval.upper_limit + lower_limit) / two;

            // Between two neighboring floats the midpoint rounds to one of
            // them, and for huge limits it can overflow. Halving would then
            // never end.
            if !(lower_limit < midpoint && midpoint < pinterval.upper_limit) {
                return Err(IntegrateError::ToleranceNotReached);
            }

            qinterval = SubInterval {
                lower_limit,
                upper_limit: midpoint,
                function: [F::nan(); 5],
                interval: None,
            };

            qinterval.function[0] = pinterval.function[0];
            qinterval.function[2] = pinterval.function[1];
            qinterval.function[4] = pinterval.function[2];

            qinterval.interval = Some(pinterval);

            pinterval = Box::new(qinterval);
        }

        // Update Simpson's rule for the new interval
        (s1, s2) = simpson_rule_update(&func, &mut pinterval);
        epsilon = epsilon_density * (pinterval.upper_limit - pinterval.lower_limit);
    }
    Err(IntegrateError::ToleranceNotReached)
}

// tests in tests/test_adaptive_quadrature.rs
