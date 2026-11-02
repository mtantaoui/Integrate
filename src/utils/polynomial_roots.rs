//! Zeros of orthogonal polynomials by Newton's method on their three-term
//! recurrence, used for the Gauss-Hermite and Gauss-Laguerre rules.

use num::Float;

const MAX_NEWTON_ITERATIONS: usize = 100;

const RESCALE_THRESHOLD: f64 = 1e150;

/// Last two terms of a three-term recurrence $p_0, p_1, \ldots, p_n$ at one
/// point, and the number of sign changes along the sequence.
///
/// The true values are `p * exp(log_scale)` and `p_prev * exp(log_scale)`.
/// For orthogonal polynomials the sign changes are a Sturm count: the number
/// of zeros of $p_n$ on one side of the evaluation point.
pub(crate) struct Terms {
    /// $p_n$ (scaled).
    pub p: f64,
    /// $p_{n-1}$ (scaled).
    pub p_prev: f64,
    pub log_scale: f64,
    pub sign_changes: usize,
}

/// Runs $p_{j+1} = \text{step}(c_j, p_j, p_{j-1})$ over `coeffs`, from $p_0$
/// and $p_{-1} = 0$.
///
/// The recurrence first runs unscaled, which is several times faster (the
/// overflow check would sit on the critical path of every step). Only if the
/// result is large is it rerun with rescaling (dividing both terms by a large
/// constant whenever they grow past it), so that it works for any degree.
#[inline]
pub(crate) fn recurrence<C>(p0: f64, coeffs: &[C], step: impl Fn(&C, f64, f64) -> f64) -> Terms {
    let terms = run::<C, false>(p0, coeffs, &step);
    // Below the threshold (which also excludes inf and NaN), derived values
    // such as p' and the Newton step have ample headroom before overflowing.
    if terms.p.abs() < RESCALE_THRESHOLD && terms.p_prev.abs() < RESCALE_THRESHOLD {
        terms
    } else {
        run::<C, true>(p0, coeffs, &step)
    }
}

#[inline(always)]
fn run<C, const RESCALE: bool>(
    p0: f64,
    coeffs: &[C],
    step: &impl Fn(&C, f64, f64) -> f64,
) -> Terms {
    let (mut p, mut p_prev, mut log_scale) = (p0, 0.0, 0.0);
    let mut sign_changes = 0;
    let mut negative = p0 < 0.0;
    for c in coeffs {
        let next = step(c, p, p_prev);
        p_prev = p;
        p = next;
        // Branchless: sign changes are data dependent and would mispredict.
        // An exact zero counts as positive, which only matters exactly at a
        // zero of some p_j, never at the points where counts are used.
        let next_negative = next < 0.0;
        sign_changes += (next_negative != negative) as usize;
        negative = next_negative;
        if RESCALE && next.abs() > RESCALE_THRESHOLD {
            p /= RESCALE_THRESHOLD;
            p_prev /= RESCALE_THRESHOLD;
            log_scale += RESCALE_THRESHOLD.ln();
        }
    }
    Terms {
        p,
        p_prev,
        log_scale,
        sign_changes,
    }
}

/// $p_n(x)$ and $p_n'(x)$, both scaled by $e^{-\text{log\_scale}}$, and the
/// number of zeros of $p_n$ on the side of $x$ where the search started.
pub(crate) struct Eval {
    pub p: f64,
    pub dp: f64,
    pub log_scale: f64,
    pub count: usize,
}

/// $1 / (\text{dp}\\, e^{\text{log\_scale}})^2$, without overflow.
pub(crate) fn inverse_square(dp: f64, log_scale: f64) -> f64 {
    if log_scale == 0.0 {
        1.0 / (dp * dp)
    } else {
        (-2.0 * (dp.abs().ln() + log_scale)).exp()
    }
}

/// Converts `f64` nodes or weights to `F`.
pub(crate) fn cast<F: Float>(values: Vec<f64>) -> Vec<F> {
    values
        .into_iter()
        .map(|v| F::from(v).expect("failed to convert quadrature node/weight"))
        .collect()
}

/// Finds zero number `found.len()` of $p_n$ (counted from the side where the
/// search started), given the zeros `found` already located on that side.
///
/// `anchor` is the previous zero (or a bound on all zeros for the first one)
/// and `guess` an estimate of the wanted zero. Newton's method on the deflated
/// polynomial $p(x) / \prod_k (x - r_k)$ (Maehly's method) is run from the
/// guess, and the Sturm count confirms which zero it reached. If it is not
/// the wanted one, the guess is moved by bisection towards `anchor` until the
/// Sturm count shows it lies between `anchor` and the wanted zero; from there
/// deflated Newton converges monotonically to it.
///
/// Returns the zero and the evaluation there.
///
/// # Panics
///
/// Panics (naming `rule`) if the iteration does not converge.
pub(crate) fn find_root(
    rule: &str,
    anchor: f64,
    guess: f64,
    found: &[f64],
    eval: impl Fn(f64) -> Eval,
) -> (f64, Eval) {
    let index = found.len();

    // A zero is the wanted one iff a point just before it (towards the
    // anchor) has exactly `index` zeros on the anchor side.
    let is_wanted = |x: f64| eval(x + 1e-8 * (anchor - x)).count == index;

    let fast = deflated_newton(guess, found, &eval).filter(|&(x, _)| is_wanted(x));
    fast.or_else(|| {
        let mut x = guess;
        if eval(x).count < index {
            // Guess lies beyond the previous zero: reflect it to the other side.
            x = 2.0 * anchor - x;
        }
        for _ in 0..200 {
            // `<` too: right next to the anchor, rounding in the previous
            // zero can make the count one short.
            if eval(x).count <= index {
                return deflated_newton(x, found, &eval);
            }
            x = 0.5 * (anchor + x);
        }
        None
    })
    .unwrap_or_else(|| {
        panic!("{rule}: zero {index} did not converge within {MAX_NEWTON_ITERATIONS} Newton iterations")
    })
}

fn deflated_newton(start: f64, found: &[f64], eval: impl Fn(f64) -> Eval) -> Option<(f64, Eval)> {
    let mut x = start;
    let mut prev_step = f64::INFINITY;
    for _ in 0..MAX_NEWTON_ITERATIONS {
        let e = eval(x);
        let dx = e.p / (e.dp - e.p * sum_inverse_distances(x, found));
        // Once close, rounding noise in p makes the step stall at the ulp
        // level instead of shrinking further: stop there.
        let stalled = dx.abs() <= 1e-10 * x.abs() && dx.abs() >= prev_step;
        x -= dx;
        if !x.is_finite() {
            return None;
        }
        // Convergence is quadratic, so once a step is this small the new x is
        // accurate to rounding.
        if stalled || dx.abs() <= 1e-14 * x.abs() || dx == 0.0 {
            return Some((x, eval(x)));
        }
        prev_step = dx.abs();
    }
    None
}

/// $\sum_k 1 / (x - r_k)$, with independent partial sums so it vectorizes.
fn sum_inverse_distances(x: f64, roots: &[f64]) -> f64 {
    let (chunks, tail) = roots.as_chunks::<4>();
    let mut acc = [0.0; 4];
    for chunk in chunks {
        for (a, r) in acc.iter_mut().zip(chunk) {
            *a += 1.0 / (x - r);
        }
    }
    acc.iter().sum::<f64>() + tail.iter().map(|r| 1.0 / (x - r)).sum::<f64>()
}
