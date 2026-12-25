//! Integrals of sampled data.
//!
//! The other modules evaluate an integrand at nodes of their choosing. The
//! functions here integrate values that already exist, such as measurements or
//! the trajectory of a simulation.
//!
//! | Function | Samples | Exact for |
//! |---|---|---|
//! | [`trapezoid`] | evenly spaced | straight lines |
//! | [`trapezoid_xy`] | at given abscissas | straight lines |
//! | [`simpson`] | evenly spaced | cubics (quadratics for an even number of samples) |
//! | [`cumulative_trapezoid`] | evenly spaced | straight lines |
//!
//! They agree with the functions of the same names in `scipy.integrate`. Fewer
//! than two samples give 0. Sums are accumulated in `f64`.
//!
//! # Example
//!
//! The ITAE criterion $\int_0^T t\\,|e(t)|\\,dt$ of a simulated control error:
//!
//! ```
//! use integrate::sampled::simpson;
//!
//! let dt = 0.01;
//! let t_abs_e: Vec<f64> = (0..=2000)
//!     .map(|i| i as f64 * dt)
//!     .map(|t| t * (-t).exp().abs())
//!     .collect();
//! let itae = simpson(&t_abs_e, dt);
//! assert!((itae - 1.0).abs() < 1e-7);
//! ```

use num::Float;

use crate::utils::integrand::to_float;

fn as_f64<F: Float>(value: F) -> f64 {
    value.to_f64().expect("failed to convert sample to f64")
}

/// Trapezoidal rule for samples `y` with constant spacing `dx`.
///
/// Returns 0 for fewer than two samples.
///
/// ```
/// let area = integrate::sampled::trapezoid(&[1.0, 2.0, 4.0], 0.5);
/// assert_eq!(area, 2.25);
/// ```
pub fn trapezoid<F: Float>(y: &[F], dx: F) -> F {
    let [first, inner @ .., last] = y else {
        return F::zero();
    };
    let ends = 0.5 * (as_f64(*first) + as_f64(*last));
    let sum = inner.iter().fold(ends, |sum, y| sum + as_f64(*y));
    to_float(sum * as_f64(dx))
}

/// Trapezoidal rule for samples `y` at the abscissas `x`, which may be unevenly
/// spaced.
///
/// Intervals where `x` decreases count negatively. Returns 0 for fewer than two
/// samples.
///
/// # Panics
///
/// Panics if `x` and `y` have different lengths.
///
/// ```
/// let area = integrate::sampled::trapezoid_xy(&[0.0, 1.0, 3.0], &[1.0, 2.0, 4.0]);
/// assert_eq!(area, 7.5);
/// ```
pub fn trapezoid_xy<F: Float>(x: &[F], y: &[F]) -> F {
    assert_eq!(x.len(), y.len(), "x and y must have the same length");
    let sum = x.windows(2).zip(y.windows(2)).fold(0.0, |sum, (x, y)| {
        sum + (as_f64(x[1]) - as_f64(x[0])) * 0.5 * (as_f64(y[0]) + as_f64(y[1]))
    });
    to_float(sum)
}

/// Simpson's rule for samples `y` with constant spacing `dx`.
///
/// Simpson's rule covers two intervals at a time, so it needs an odd number of
/// samples. For an even number, the last interval is integrated with the
/// parabola through the last three samples,
/// $$\Delta x \left(\tfrac{5}{12} y_n + \tfrac{2}{3} y_{n-1} - \tfrac{1}{12} y_{n-2}\right),$$
/// as SciPy does since version 1.11.
///
/// Returns 0 for fewer than two samples; two samples give the trapezoidal rule.
///
/// ```
/// // x² on [0, 3]
/// let area: f64 = integrate::sampled::simpson(&[0.0, 1.0, 4.0, 9.0], 1.0);
/// assert!((area - 9.0).abs() < 1e-14);
/// ```
pub fn simpson<F: Float>(y: &[F], dx: F) -> F {
    if y.len() < 3 {
        return trapezoid(y, dx);
    }
    // Panels of two intervals share their end samples; on an even number of
    // samples they leave out the last interval.
    let panels = y.windows(3).step_by(2).fold(0.0, |sum, y| {
        sum + as_f64(y[0]) + 4.0 * as_f64(y[1]) + as_f64(y[2])
    });
    let mut sum = panels / 3.0;
    if let ([.., y0, y1, y2], true) = (y, y.len() % 2 == 0) {
        sum += (5.0 * as_f64(*y2) + 8.0 * as_f64(*y1) - as_f64(*y0)) / 12.0;
    }
    to_float(sum * as_f64(dx))
}

/// Running trapezoidal integral of samples `y` with constant spacing `dx`:
/// `out[i]` receives the integral from the first sample to sample `i`, so
/// `out[0]` is 0.
///
/// # Panics
///
/// Panics if `y` and `out` have different lengths.
///
/// ```
/// let mut out = [0.0; 3];
/// integrate::sampled::cumulative_trapezoid(&[1.0, 2.0, 4.0], 0.5, &mut out);
/// assert_eq!(out, [0.0, 0.75, 2.25]);
/// ```
pub fn cumulative_trapezoid<F: Float>(y: &[F], dx: F, out: &mut [F]) {
    assert_eq!(y.len(), out.len(), "y and out must have the same length");
    let Some((first, rest)) = out.split_first_mut() else {
        return;
    };
    *first = F::zero();
    let dx = as_f64(dx);
    let mut sum = 0.0;
    for (out, y) in rest.iter_mut().zip(y.windows(2)) {
        sum += 0.5 * (as_f64(y[0]) + as_f64(y[1]));
        *out = to_float(sum * dx);
    }
}
