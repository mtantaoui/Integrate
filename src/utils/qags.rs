//! Port of QUADPACK's `dqagse`, `dqagie`, `dqpsrt`, `dqelg`, `dqk21` and
//! `dqk15i` (public domain,
//! <https://www.netlib.org/quadpack/>): R. Piessens, E. de Doncker-Kapenga,
//! C. W. Überhuber, D. K. Kahaner, *QUADPACK: A Subroutine Package for
//! Automatic Integration*, Springer, 1983.
//!
//! Differences from the original:
//!
//! - any of the six Gauss-Kronrod rules can be used;
//! - an interval is not split if a node of its halves would round to an end,
//!   and the computation stops when the error of such intervals alone exceeds
//!   the tolerance;
//! - the list of intervals is always sorted completely, while QUADPACK only
//!   sorts its start when few subdivisions are left;
//! - a non-finite value of the integrand stops the computation;
//! - the result counts as converged whenever its error meets the tolerance,
//!   even if the last allowed subdivision was needed for it.
//!
//! Interval ends, nodes and sums are in `f64`; nodes are rounded to `F` for the
//! integrand, and round-off is measured with the epsilon of `F`.

use num::Float;

use crate::{
    adaptive_quadrature::{AdaptiveOptions, AdaptiveStatus},
    utils::{integrand::to_float, kronrod::KronrodTable},
};

/// Stands for "no error estimate yet", as in QUADPACK.
const OVERFLOW: f64 = f64::MAX;

/// Result of [`integrate`], in `f64`.
pub struct Outcome {
    pub value: f64,
    pub error: f64,
    pub n_evals: usize,
    pub status: AdaptiveStatus,
}

/// Interval with its Kronrod estimate.
#[derive(Clone, Copy)]
struct Interval {
    a: f64,
    b: f64,
    value: f64,
    error: f64,
}

impl Interval {
    fn width(&self) -> f64 {
        self.b - self.a
    }
}

/// Estimates of one application of a Gauss-Kronrod rule.
#[derive(Clone, Copy, Default)]
struct Estimate {
    value: f64,
    error: f64,
    /// Approximation to $\int |f|$.
    abs: f64,
    /// Approximation to $\int |f - \text{mean}(f)|$.
    deviation: f64,
}

/// Machine constants of the float type of the integrand.
#[derive(Clone, Copy)]
struct Machine {
    epsilon: f64,
    min_positive: f64,
}

#[inline]
fn center_and_half_width(a: f64, b: f64) -> (f64, f64) {
    // Halving first cannot overflow.
    (0.5 * a + 0.5 * b, 0.5 * b - 0.5 * a)
}

/// Domain of integration. The infinite ones are mapped to $t \in (0, 1]$ as in
/// `dqagie`, with $dx = dt/t^2$. Infinity is at $t = 0$, where floating-point
/// numbers are dense.
#[derive(Clone, Copy)]
pub enum Domain {
    /// $[a, b]$, with finite $a < b$.
    Finite(f64, f64),
    /// $[a, \infty)$, with $x = a + (1-t)/t$.
    From(f64),
    /// $(-\infty, b]$, with $x = b - (1-t)/t$.
    UpTo(f64),
    /// $(-\infty, \infty)$, as the integral of $f(x) + f(-x)$ over
    /// $[0, \infty)$.
    Whole,
}

impl Domain {
    /// Interval of the variable `t`.
    fn interval(self) -> (f64, f64) {
        match self {
            Domain::Finite(a, b) => (a, b),
            _ => (0.0, 1.0),
        }
    }

    /// Number of evaluations of the integrand for each node.
    fn evals_per_node(self) -> usize {
        match self {
            Domain::Whole => 2,
            _ => 1,
        }
    }

    /// The point `x` for a value of `t`. Infinite for `t = 0` if the domain is.
    #[inline]
    fn point(self, t: f64) -> f64 {
        match self {
            Domain::Finite(..) => t,
            Domain::From(a) => a + (1.0 - t) / t,
            Domain::UpTo(b) => b - (1.0 - t) / t,
            Domain::Whole => (1.0 - t) / t,
        }
    }
}

/// Applies the rule to the integrand on intervals of `t`.
struct Evaluator<'a, F, Func> {
    f: &'a mut Func,
    table: &'static KronrodTable,
    domain: Domain,
    machine: Machine,
    /// Points passed to the integrand, overwritten with its values.
    buffer: Vec<F>,
    /// Integrand of `t` at the nodes of one interval. Empty if the domain is
    /// finite, as the values in `buffer` are used directly.
    values: Vec<f64>,
    n_evals: usize,
}

impl<F: Float, Func: FnMut(&mut [F])> Evaluator<'_, F, Func> {
    /// Estimates for up to two intervals, with a single call to the integrand.
    /// `None` if a value, or a sum, is infinite or NaN.
    fn estimate<const N: usize>(&mut self, intervals: [(f64, f64); N]) -> Option<[Estimate; N]> {
        let nodes = self.table.len();
        let points = nodes * self.domain.evals_per_node();
        let buffer = &mut self.buffer[..N * points];
        for ((a, b), chunk) in intervals.into_iter().zip(buffer.chunks_exact_mut(points)) {
            let (center, half) = center_and_half_width(a, b);
            // For the whole line, the second half of the chunk is for -x.
            let (right, left) = chunk.split_at_mut(nodes);
            // The domain is matched here and not for each node, for speed.
            match self.domain {
                Domain::Finite(..) => self.table.write_nodes(right, |x| center + half * x),
                domain => self
                    .table
                    .write_nodes(right, |x| domain.point(center + half * x)),
            }
            for (x, mirrored) in right.iter().zip(left) {
                *mirrored = -*x;
            }
        }
        (self.f)(buffer);
        self.n_evals += buffer.len();

        let mut estimates = [Estimate::default(); N];
        for (((a, b), chunk), out) in intervals
            .into_iter()
            .zip(buffer.chunks_exact(points))
            .zip(&mut estimates)
        {
            let (center, half) = center_and_half_width(a, b);
            if let Domain::Finite(..) = self.domain {
                *out = estimate(self.table, chunk, half, self.machine)?;
                continue;
            }
            let (right, left) = chunk.split_at(nodes);
            for (y, fx) in self.values.iter_mut().zip(right) {
                *y = fx.to_f64().unwrap();
            }
            for (y, fx) in self.values.iter_mut().zip(left) {
                *y += fx.to_f64().unwrap();
            }
            for (j, y) in self.values.iter_mut().enumerate() {
                let t = center + half * self.table.node(j);
                // t² could underflow.
                *y = *y / t / t;
            }
            *out = estimate(self.table, &self.values, half, self.machine)?;
        }
        Some(estimates)
    }

    /// Whether the points for all the nodes on $[a, b]$ are finite, and
    /// strictly between the points for $a$ and $b$, after rounding to `F`.
    fn can_evaluate(&self, a: f64, b: f64) -> bool {
        let (center, half) = center_and_half_width(a, b);
        let ends = (self.domain.point(a), self.domain.point(b));
        let (low, high) = (ends.0.min(ends.1), ends.0.max(ends.1));
        // The outermost nodes are the closest to the ends.
        [self.table.node(0), -self.table.node(0)]
            .into_iter()
            .all(|node| {
                let x: F = to_float(self.domain.point(center + half * node));
                let x = x.to_f64().unwrap();
                x.is_finite() && low < x && x < high
            })
    }
}

/// `dqk21` and its variants, from the values at the nodes in ascending order.
/// Returns `None` if a value, or a sum, is infinite or NaN.
fn estimate<V: Float>(
    table: &KronrodTable,
    values: &[V],
    half: f64,
    machine: Machine,
) -> Option<Estimate> {
    let last = table.len() - 1;
    let values = &values[..=last];
    let value = |j: usize| values[j].to_f64().unwrap();
    let middle = last / 2;

    let [weight, gauss_weight] = table.weights(middle);
    let center = value(middle);
    let mut gauss = gauss_weight * center;
    let mut kronrod = weight * center;
    let mut abs = kronrod.abs();
    // The nodes shared with the Gauss rule first, then the others.
    for j in (1..middle).step_by(2) {
        let [weight, gauss_weight] = table.weights(j);
        let (left, right) = (value(j), value(last - j));
        gauss += gauss_weight * (left + right);
        kronrod += weight * (left + right);
        abs += weight * (left.abs() + right.abs());
    }
    for j in (0..middle).step_by(2) {
        let [weight, _] = table.weights(j);
        let (left, right) = (value(j), value(last - j));
        kronrod += weight * (left + right);
        abs += weight * (left.abs() + right.abs());
    }

    let mean = 0.5 * kronrod;
    let mut deviation = weight * (center - mean).abs();
    for j in 0..middle {
        let [weight, _] = table.weights(j);
        deviation += weight * ((value(j) - mean).abs() + (value(last - j) - mean).abs());
    }

    let result = kronrod * half;
    abs *= half;
    deviation *= half;
    // `abs` is a sum of absolute values: it is finite only if all values are.
    if !(abs.is_finite() && result.is_finite() && deviation.is_finite()) {
        return None;
    }

    let mut error = ((kronrod - gauss) * half).abs();
    if deviation != 0.0 && error != 0.0 {
        error = deviation * (200.0 * error / deviation).powf(1.5).min(1.0);
    }
    if abs > machine.min_positive / (50.0 * machine.epsilon) {
        error = error.max(50.0 * machine.epsilon * abs);
    }
    Some(Estimate {
        value: result,
        error,
        abs,
        deviation,
    })
}

/// `dqelg`: extrapolation of a sequence with Wynn's epsilon algorithm.
struct EpsilonTable {
    /// The last two diagonals of the table. Index 0 is not used, to keep the
    /// numbering of QUADPACK.
    values: [f64; 53],
    len: usize,
    /// The last three results.
    results: [f64; 3],
    calls: usize,
    epsilon: f64,
}

impl EpsilonTable {
    const MAX_LEN: usize = 50;

    fn new(first: f64, epsilon: f64) -> Self {
        let mut values = [0.0; 53];
        values[1] = first;
        Self {
            values,
            len: 1,
            results: [0.0; 3],
            calls: 0,
            epsilon,
        }
    }

    fn push(&mut self, value: f64) {
        self.len += 1;
        self.values[self.len] = value;
    }

    /// Returns the limit of the sequence and an error estimate.
    fn extrapolate(&mut self) -> (f64, f64) {
        self.calls += 1;
        let (result, error) = self.new_diagonal();
        (result, error.max(5.0 * self.epsilon * result.abs()))
    }

    fn new_diagonal(&mut self) -> (f64, f64) {
        let table = &mut self.values;
        let mut result = table[self.len];
        let mut error = OVERFLOW;
        if self.len < 3 {
            return (result, error);
        }
        table[self.len + 2] = table[self.len];
        let new_elements = (self.len - 1) / 2;
        table[self.len] = OVERFLOW;
        let old_len = self.len;
        let mut k = old_len;
        for i in 1..=new_elements {
            //       e0
            //  e3   e1   new
            //       e2
            let (e0, e1, e2) = (table[k - 2], table[k - 1], table[k + 2]);
            let (delta2, delta3) = (e2 - e1, e1 - e0);
            let (err2, err3) = (delta2.abs(), delta3.abs());
            let tol2 = e2.abs().max(e1.abs()) * self.epsilon;
            let tol3 = e1.abs().max(e0.abs()) * self.epsilon;
            if err2 <= tol2 && err3 <= tol3 {
                // e0, e1 and e2 are equal to within machine accuracy.
                return (e2, err2 + err3);
            }
            let e3 = table[k];
            table[k] = e1;
            let delta1 = e1 - e3;
            let tol1 = e1.abs().max(e3.abs()) * self.epsilon;
            // Leave out a part of the table if two elements are very close, or
            // if it behaves irregularly.
            if delta1.abs() <= tol1 || err2 <= tol2 || err3 <= tol3 {
                self.len = 2 * i - 1;
                break;
            }
            let ss = 1.0 / delta1 + 1.0 / delta2 - 1.0 / delta3;
            if (ss * e1).abs() <= 1e-4 {
                self.len = 2 * i - 1;
                break;
            }
            let new = e1 + 1.0 / ss;
            table[k] = new;
            k -= 2;
            let new_error = err2 + (new - e2).abs() + err3;
            if new_error <= error {
                error = new_error;
                result = new;
            }
        }

        // Shift the table.
        if self.len == Self::MAX_LEN {
            self.len = 2 * (Self::MAX_LEN / 2) - 1;
        }
        let first = if old_len.is_multiple_of(2) { 2 } else { 1 };
        for i in 0..=new_elements {
            table[first + 2 * i] = table[first + 2 * i + 2];
        }
        if old_len != self.len {
            let start = old_len - self.len + 1;
            table.copy_within(start..start + self.len, 1);
        }

        if self.calls < 4 {
            self.results[self.calls - 1] = result;
            return (result, OVERFLOW);
        }
        let [r1, r2, r3] = self.results;
        self.results = [r2, r3, result];
        (
            result,
            (result - r3).abs() + (result - r2).abs() + (result - r1).abs(),
        )
    }
}

/// `dqpsrt`: `order` lists the intervals by decreasing error. The one at
/// `position` was replaced by its halves `larger` and `smaller`, named after
/// their errors; puts them in their places. Returns the new position of the
/// next interval to split.
fn reorder(
    order: &mut Vec<usize>,
    intervals: &[Interval],
    mut position: usize,
    larger: usize,
    smaller: usize,
) -> usize {
    let error = |i: usize| intervals[i].error;
    order.remove(position);
    // Only for a difficult integrand, where splitting increased the error.
    while position > 0 && error(larger) > error(order[position - 1]) {
        position -= 1;
    }
    let mut insert = |from: usize, new: usize| {
        let place = order[from..]
            .iter()
            .position(|i| error(new) >= error(*i))
            .map_or(order.len(), |offset| from + offset);
        order.insert(place, new);
        place
    };
    let place = insert(position, larger);
    insert(place + 1, smaller);
    position
}

/// `dqagse` and `dqagie`: integral over `domain`, with valid options.
///
/// `f` overwrites a slice of points with the values of the integrand.
pub fn integrate<F: Float>(
    f: &mut impl FnMut(&mut [F]),
    domain: Domain,
    options: &AdaptiveOptions,
) -> Outcome {
    let table = options.rule.table();
    let machine = Machine {
        epsilon: F::epsilon().to_f64().unwrap(),
        min_positive: F::min_positive_value().to_f64().unwrap(),
    };
    let tolerance = |value: f64| options.abs_tol.max(options.rel_tol * value.abs());
    let limit = options.max_subdivisions;
    let non_finite = |n_evals| Outcome {
        value: f64::NAN,
        error: f64::NAN,
        n_evals,
        status: AdaptiveStatus::NonFinite,
    };
    let mut rule = Evaluator {
        f,
        table,
        domain,
        machine,
        buffer: vec![F::zero(); 2 * table.len() * domain.evals_per_node()],
        values: match domain {
            Domain::Finite(..) => Vec::new(),
            _ => vec![0.0; table.len()],
        },
        n_evals: 0,
    };

    // First approximation.
    let (a, b) = domain.interval();
    let half = center_and_half_width(a, b).1;
    let Some([first]) = rule.estimate([(a, b)]) else {
        return non_finite(rule.n_evals);
    };
    let first_evals = rule.n_evals;
    let done = |status| Outcome {
        value: first.value,
        error: first.error,
        n_evals: first_evals,
        status,
    };
    let bound = tolerance(first.value);
    if (first.error <= bound && first.error != first.deviation) || first.error == 0.0 {
        return done(AdaptiveStatus::Converged);
    }
    if first.error <= 100.0 * machine.epsilon * first.abs && first.error > bound {
        return done(AdaptiveStatus::RoundOff);
    }
    if limit == 1 {
        return done(if first.error <= bound {
            AdaptiveStatus::Converged
        } else {
            AdaptiveStatus::MaxSubdivisions
        });
    }

    let mut intervals = vec![Interval {
        a,
        b,
        value: first.value,
        error: first.error,
    }];
    // Intervals that can be split, by decreasing error, and the position in
    // this list of the next one to split.
    let mut order = vec![0];
    let mut position = 0;

    // Sums over all the intervals.
    let mut area = first.value;
    let mut error_sum = first.error;

    // Best extrapolated result.
    let mut result = first.value;
    let mut error = OVERFLOW;
    let mut correction = 0.0;
    let mut bound_extrapolated = bound;

    let mut epsilon_table = EpsilonTable::new(first.value, machine.epsilon);
    let mut attempts_without_gain = 0;
    // While `extrapolating`, the larger intervals are split until their error
    // is small enough for the next extrapolation.
    let mut extrapolating = false;
    let mut can_extrapolate = true;
    // Intervals up to this width are the smallest ones.
    let mut small = 0.75 * half;
    let mut error_of_larger = 0.0;

    // Error of the intervals that cannot be split.
    let mut fixed_error = 0.0;

    let mut round_off = [0_usize; 3];
    let mut table_round_off = false;
    let mut converged_by_sum = false;

    let mut status = loop {
        // Take out the intervals that floating-point numbers cannot resolve.
        // Without them the sequence of estimates stops making sense, so there
        // is no further extrapolation.
        let split = loop {
            let Some(&index) = order.get(position) else {
                break None;
            };
            let Interval { a, b, .. } = intervals[index];
            let middle = center_and_half_width(a, b).0;
            if rule.can_evaluate(a, middle) && rule.can_evaluate(middle, b) {
                break Some((index, middle));
            }
            order.remove(position);
            fixed_error += intervals[index].error;
            if fixed_error > tolerance(area) {
                break None;
            }
            position = 0;
            extrapolating = false;
            can_extrapolate = false;
        };
        let Some((index, middle)) = split else {
            break Some(AdaptiveStatus::RoundOff);
        };

        // Bisect the interval.
        let old = intervals[index];
        let Some([left, right]) = rule.estimate([(old.a, middle), (middle, old.b)]) else {
            return non_finite(rule.n_evals);
        };

        // Improve the previous approximations.
        let value_12 = left.value + right.value;
        let error_12 = left.error + right.error;
        // In this order, as the extrapolation is sensitive to rounding.
        error_sum = error_sum + error_12 - old.error;
        area = area + value_12 - old.value;
        let count = intervals.len() + 1;
        if left.deviation != left.error && right.deviation != right.error {
            if (old.value - value_12).abs() <= 1e-5 * value_12.abs() && error_12 >= 0.99 * old.error
            {
                round_off[usize::from(extrapolating)] += 1;
            }
            if count > 10 && error_12 > old.error {
                round_off[2] += 1;
            }
        }
        let bound = tolerance(area);

        let mut status = None;
        if round_off[0] + round_off[1] >= 10 || round_off[2] >= 20 {
            status = Some(AdaptiveStatus::RoundOff);
        }
        if round_off[1] >= 5 {
            table_round_off = true;
        }
        if count == limit {
            status = Some(AdaptiveStatus::MaxSubdivisions);
        }
        // The integrand behaves badly at a point of the interval.
        if old.a.abs().max(old.b.abs())
            <= (1.0 + 100.0 * machine.epsilon) * (middle.abs() + 1000.0 * machine.min_positive)
        {
            status = Some(AdaptiveStatus::RoundOff);
        }

        // Replace the interval by its halves.
        let left = Interval {
            a: old.a,
            b: middle,
            value: left.value,
            error: left.error,
        };
        let right = Interval {
            a: middle,
            b: old.b,
            value: right.value,
            error: right.error,
        };
        let (larger, smaller) = if right.error > left.error {
            (right, left)
        } else {
            (left, right)
        };
        intervals[index] = larger;
        intervals.push(smaller);
        position = reorder(&mut order, &intervals, position, index, count - 1);

        if error_sum <= bound {
            converged_by_sum = true;
            break status;
        }
        if status.is_some() {
            break status;
        }
        if count == 2 {
            error_of_larger = error_sum;
            bound_extrapolated = bound;
            epsilon_table.push(area);
            continue;
        }
        if !can_extrapolate {
            continue;
        }

        error_of_larger -= old.error;
        if left.width() > small {
            error_of_larger += error_12;
        }
        if !extrapolating {
            // Wait until the next interval to split is one of the smallest.
            if intervals[order[position]].width() > small {
                continue;
            }
            extrapolating = true;
            position = 1;
        }
        if !table_round_off && error_of_larger > bound_extrapolated {
            // Before splitting the smallest interval, decrease the error of
            // the larger ones. Those too far down the list can no longer be
            // reached with the subdivisions left.
            let reachable = if count > 2 + limit / 2 {
                limit + 3 - count
            } else {
                count
            };
            let larger = order[..reachable]
                .iter()
                .skip(position)
                .position(|i| intervals[*i].width() > small);
            if let Some(offset) = larger {
                position += offset;
                continue;
            }
        }

        // Extrapolate.
        epsilon_table.push(area);
        let (new_result, new_error) = epsilon_table.extrapolate();
        attempts_without_gain += 1;
        let stalled = attempts_without_gain > 5 && error < 1e-3 * error_sum;
        if new_error < error {
            attempts_without_gain = 0;
            error = new_error;
            result = new_result;
            correction = error_of_larger;
            bound_extrapolated = tolerance(new_result);
            if error <= bound_extrapolated {
                break stalled.then_some(AdaptiveStatus::RoundOff);
            }
        }
        if epsilon_table.len == 1 {
            can_extrapolate = false;
        }
        if stalled {
            break Some(AdaptiveStatus::RoundOff);
        }

        // Go on with the smallest interval.
        position = 0;
        extrapolating = false;
        small *= 0.5;
        error_of_larger = error_sum;
    };

    // Choose between the extrapolated result and the sum over the intervals.
    let mut use_sum = converged_by_sum || error == OVERFLOW;
    if !use_sum && (status.is_some() || table_round_off) {
        if table_round_off {
            error += correction;
        }
        status = status.or(Some(AdaptiveStatus::RoundOff));
        use_sum = if result != 0.0 && area != 0.0 {
            error / result.abs() > error_sum / area.abs()
        } else {
            error > error_sum
        };
    }
    if use_sum {
        result = intervals.iter().map(|interval| interval.value).sum();
        error = error_sum;
    } else {
        // Test on divergence.
        let one_sign = first.value.abs() >= (1.0 - 50.0 * machine.epsilon) * first.abs;
        let negligible = result.abs().max(area.abs()) <= 0.01 * first.abs;
        let ratio = result / area;
        if area != 0.0
            && (one_sign || !negligible)
            && (!(0.01..=100.0).contains(&ratio) || error_sum > area.abs())
        {
            status = Some(AdaptiveStatus::Divergent);
        }
    }
    if !result.is_finite() {
        return non_finite(rule.n_evals);
    }
    let status = match status {
        Some(AdaptiveStatus::Divergent) => AdaptiveStatus::Divergent,
        _ if error <= tolerance(result) => AdaptiveStatus::Converged,
        status => status.unwrap_or(AdaptiveStatus::RoundOff),
    };
    Outcome {
        value: result,
        error,
        n_evals: rule.n_evals,
        status,
    }
}
