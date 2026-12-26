//! Quasi-Monte Carlo integration and low-discrepancy sequences.
//!
//! [`qmc_integrate`] integrates a function of several variables over a box, with
//! an error estimate.
//!
//! [`Sobol`] and [`Halton`] generate points that fill the unit cube
//! $[0, 1)^d$ more evenly than random points. The average of a smooth function
//! over $n$ of them approaches its integral with an error close to $O(1/n)$,
//! against $O(1/\sqrt n)$ for random points. They also make good starting
//! populations for optimizers.
//!
//! | Constructor | Points |
//! |---|---|
//! | [`Sobol::new`] | Sobol sequence, up to 1024 dimensions |
//! | [`Sobol::scrambled`] | Sobol sequence with random scrambling |
//! | [`Halton::new`] | Halton sequence |
//! | [`Halton::shifted`] | Halton sequence with a random shift |
//!
//! Prefer the randomized forms. Their points are uniformly distributed, so an
//! average over them is an unbiased estimate, and repeating it with different
//! seeds shows how accurate it is. The plain sequences start at the origin,
//! where many integrands are special.
//!
//! Above about 10 dimensions, use [`Sobol`]: the coordinates of Halton points
//! become strongly correlated.
//!
//! # Example
//!
//! ```
//! use integrate::qmc::Sobol;
//!
//! // ∫∫∫ (x + y + z)² over the unit cube is 5/2.
//! let mut points = vec![0.0; 1024 * 3];
//! Sobol::scrambled(3, 42)?.fill(&mut points);
//! let sum: f64 = points
//!     .chunks_exact(3)
//!     .map(|p| (p[0] + p[1] + p[2]).powi(2))
//!     .sum();
//! assert!((sum / 1024.0 - 2.5).abs() < 1e-3);
//! # Ok::<(), integrate::IntegrateError>(())
//! ```
//!
//! # Reproducibility
//!
//! The points for a given dimension and seed are the same on every platform
//! and are part of the public interface: changing them is a breaking change.
//!
//! Let `sm(s, i)` be output number `i`, from 0, of the SplitMix64 generator
//! started at state `s`.
//!
//! - Dimension `j` of a scrambled Sobol sequence uses the upper 32 bits of
//!   `sm(seed, j)` as its key.
//! - Dimension `j` of a shifted Halton sequence is shifted by the upper 53 bits
//!   of `sm(seed, j)`, times $2^{-53}$.
//! - Randomization `r` of [`qmc_integrate`] uses the points of
//!   `Sobol::scrambled(dim, sm(seed, r))`.

use crate::{
    error::IntegrateError,
    utils::sobol_table::{INITIAL_NUMBERS, POLYNOMIALS},
};

/// Number of points of a Sobol sequence with 32-bit direction numbers.
const SOBOL_POINTS: u64 = 1 << 32;

/// The table leaves out the first dimension, which needs no polynomial.
const MAX_SOBOL_DIMENSION: usize = POLYNOMIALS.len() + 1;

/// $2^{-32}$.
const SOBOL_UNIT: f64 = 1.0 / SOBOL_POINTS as f64;

/// Output number `i`, from 0, of the SplitMix64 generator started at `state`.
fn split_mix(state: u64, i: usize) -> u64 {
    let i = i as u64 + 1;
    let z = state.wrapping_add(i.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Owen scrambling of the binary digits of `x`: whether a digit is flipped
/// depends on `key` and on all the digits before it.
///
/// The digits are reversed because in additions, and in products, a bit of the
/// result only depends on the bits below it. The hash is the one of N. Vegdahl,
/// [Building a Better LK Hash](https://psychopath.io/post/2021_01_30_building_a_better_lk_hash).
/// The original constants of Burley, *Practical Hash-based Owen Scrambling*,
/// give correlated flips, which makes the error of an integral up to 1.6 times
/// larger than with exact Owen scrambling.
#[inline]
fn owen_scramble(x: u32, key: u32) -> u32 {
    let mut x = x.reverse_bits();
    x ^= x.wrapping_mul(0x3D20_ADEA);
    x = x.wrapping_add(key);
    x = x.wrapping_mul((key >> 16) | 1);
    x ^= x.wrapping_mul(0x0552_6C56);
    x ^= x.wrapping_mul(0x53A2_2864);
    x.reverse_bits()
}

/// Number of points that [`qmc_integrate`] generates at a time.
const POINTS_PER_CHUNK: usize = 256;

/// Approximates the integral of `f` over a box, by averaging it over scrambled
/// Sobol points.
///
/// The average is computed `n_randomizations` times, with independent
/// scramblings of the same `n` points. The spread of the results gives the
/// error estimate.
///
/// # Parameters
///
/// * `f` — Integrand; receives a point with one coordinate per dimension.
/// * `bounds` — Lower and upper limit of each dimension; at most 1024
///   dimensions. Swapping two limits changes the sign of the result.
/// * `n` — Number of points per randomization; a power of two, up to $2^{32}$.
/// * `n_randomizations` — Number of randomizations, at least 2. Between 8 and
///   32 is a good choice: with fewer, the error estimate is itself uncertain;
///   beyond that, a larger `n` is a better use of the evaluations.
/// * `seed` — Seed of the scramblings. The same seed gives the same result.
///
/// `f` is evaluated `n * n_randomizations` times.
///
/// # Returns
///
/// `(estimate, standard_error)`: the mean of the randomizations and its
/// standard error. The error of the estimate is usually below two or three
/// standard errors. Both are NaN if `f` returns NaN.
///
/// If the two limits of a dimension are equal, the result is `(0, 0)` and `f`
/// is not evaluated.
///
/// # Errors
///
/// - [`IntegrateError::InvalidDimension`] if `bounds` is empty or has more than
///   1024 dimensions.
/// - [`IntegrateError::InvalidOrder`] if `n` is not a power of two or is above
///   $2^{32}$, or if `n_randomizations` is below 2.
/// - [`IntegrateError::InvalidLimits`] if a limit is infinite or NaN.
///
/// # Examples
///
/// ```
/// use integrate::qmc::qmc_integrate;
///
/// // ∫₀¹ ∫₀² ∫₀³ x y² z dz dy dx = 1/2 · 8/3 · 9/2 = 6
/// let bounds = [(0.0, 1.0), (0.0, 2.0), (0.0, 3.0)];
/// let f = |p: &[f64]| p[0] * p[1].powi(2) * p[2];
/// let (integral, error) = qmc_integrate(f, &bounds, 1024, 16, 42)?;
///
/// assert!((integral - 6.0).abs() < 1e-3);
/// assert!(error < 1e-3);
/// # Ok::<(), integrate::IntegrateError>(())
/// ```
pub fn qmc_integrate(
    mut f: impl FnMut(&[f64]) -> f64,
    bounds: &[(f64, f64)],
    n: usize,
    n_randomizations: usize,
    seed: u64,
) -> Result<(f64, f64), IntegrateError> {
    let dim = bounds.len();
    if dim == 0 || dim > MAX_SOBOL_DIMENSION {
        return Err(IntegrateError::InvalidDimension);
    }
    if !n.is_power_of_two() || n as u64 > SOBOL_POINTS || n_randomizations < 2 {
        return Err(IntegrateError::InvalidOrder);
    }
    if !bounds.iter().all(|(a, b)| a.is_finite() && b.is_finite()) {
        return Err(IntegrateError::InvalidLimits);
    }
    if bounds.iter().any(|(a, b)| a == b) {
        return Ok((0.0, 0.0));
    }

    // Lower limit and width of each dimension. Reversed limits only change the
    // sign of the volume.
    let sides: Vec<(f64, f64)> = bounds
        .iter()
        .map(|(a, b)| (a.min(*b), (b - a).abs()))
        .collect();
    let volume: f64 = bounds.iter().map(|(a, b)| b - a).product();

    let mut points = vec![0.0; n.min(POINTS_PER_CHUNK) * dim];
    let mut means = Vec::with_capacity(n_randomizations);
    for r in 0..n_randomizations {
        let mut sequence = Sobol::scrambled(dim, split_mix(seed, r))?;
        let mut sum = 0.0;
        // Both numbers are powers of two, so the chunks cover the n points.
        for _ in 0..n.div_ceil(POINTS_PER_CHUNK) {
            sequence.fill(&mut points);
            for point in points.chunks_exact_mut(dim) {
                for (x, (lower, width)) in point.iter_mut().zip(&sides) {
                    *x = lower + width * *x;
                }
                sum += f(point);
            }
        }
        means.push(volume * (sum / n as f64));
    }

    let count = n_randomizations as f64;
    let mean = means.iter().sum::<f64>() / count;
    let squares: f64 = means.iter().map(|m| (m - mean).powi(2)).sum();
    Ok((mean, (squares / (count * (count - 1.0))).sqrt()))
}

/// Sobol sequence in up to 1024 dimensions.
///
/// Uses the direction numbers of Joe and Kuo (`new-joe-kuo-6`) and generates
/// the points in Gray-code order, like their program and SciPy.
///
/// The points are balanced in blocks: use a number of points that is a power of
/// two, and start at the beginning of the sequence. Leaving out the first point,
/// or stopping between two powers of two, makes averages less accurate.
///
/// A sequence has at most $2^{32}$ points.
///
/// ```
/// use integrate::qmc::Sobol;
///
/// let mut points = [0.0; 4 * 2];
/// Sobol::new(2)?.fill(&mut points);
/// assert_eq!(points, [0.0, 0.0, 0.5, 0.5, 0.75, 0.25, 0.25, 0.75]);
/// # Ok::<(), integrate::IntegrateError>(())
/// ```
#[derive(Debug, Clone)]
pub struct Sobol {
    /// Direction numbers: 32 rows of one number per dimension.
    directions: Vec<u32>,
    /// Digits of the next point, before scrambling.
    state: Vec<u32>,
    /// Scrambling key of each dimension.
    keys: Option<Vec<u32>>,
    /// Number of the next point.
    index: u64,
}

impl Sobol {
    /// Creates the plain sequence. Its first point is the origin, and its
    /// coordinates are multiples of $2^{-32}$ in $[0, 1)$.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidDimension`] if `dim` is 0 or above 1024.
    pub fn new(dim: usize) -> Result<Self, IntegrateError> {
        if dim == 0 || dim > MAX_SOBOL_DIMENSION {
            return Err(IntegrateError::InvalidDimension);
        }
        Ok(Self {
            directions: directions(dim),
            state: vec![0; dim],
            keys: None,
            index: 0,
        })
    }

    /// Creates the sequence with random scrambling (hash-based Owen
    /// scrambling).
    ///
    /// Each point is uniformly distributed over the unit cube, and together
    /// they stay as evenly spread as the plain sequence. The coordinates are
    /// never exactly 0 or 1, so they can be passed to an inverse distribution
    /// function.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidDimension`] if `dim` is 0 or above 1024.
    pub fn scrambled(dim: usize, seed: u64) -> Result<Self, IntegrateError> {
        let mut sequence = Self::new(dim)?;
        sequence.keys = Some(
            (0..dim)
                .map(|j| (split_mix(seed, j) >> 32) as u32)
                .collect(),
        );
        Ok(sequence)
    }

    /// Moves `n` points forward without generating them.
    ///
    /// # Panics
    ///
    /// Panics if this goes past the last of the $2^{32}$ points.
    pub fn advance(&mut self, n: u64) {
        self.index = self
            .index
            .checked_add(n)
            .filter(|index| *index <= SOBOL_POINTS)
            .expect("a Sobol sequence has at most 2^32 points");
        // The point is the sum of the directions selected by its Gray code.
        // After the last point there is no next state to compute.
        let gray_code = self.index ^ (self.index >> 1);
        self.state.fill(0);
        for (k, row) in self.directions.chunks_exact(self.state.len()).enumerate() {
            if gray_code >> k & 1 == 1 {
                add_row(&mut self.state, row);
            }
        }
    }

    /// Writes the next `out.len() / dim` points to `out`, one point after the
    /// other.
    ///
    /// # Panics
    ///
    /// Panics if `out.len()` is not a multiple of the dimension, or if fewer
    /// points are left in the sequence.
    pub fn fill(&mut self, out: &mut [f64]) {
        let dim = self.state.len();
        let count = point_count(out, dim);
        assert!(
            count <= SOBOL_POINTS - self.index,
            "a Sobol sequence has at most 2^32 points"
        );
        for point in out.chunks_exact_mut(dim) {
            match &self.keys {
                None => {
                    for (x, digits) in point.iter_mut().zip(&self.state) {
                        *x = f64::from(*digits) * SOBOL_UNIT;
                    }
                }
                Some(keys) => {
                    for ((x, digits), key) in point.iter_mut().zip(&self.state).zip(keys) {
                        *x = (f64::from(owen_scramble(*digits, *key)) + 0.5) * SOBOL_UNIT;
                    }
                }
            }
            self.index += 1;
            // The Gray codes of two consecutive numbers differ in one bit.
            let k = self.index.trailing_zeros() as usize;
            if let Some(row) = self.directions.chunks_exact(dim).nth(k) {
                add_row(&mut self.state, row);
            }
        }
    }
}

#[inline]
fn add_row(state: &mut [u32], row: &[u32]) {
    for (digits, direction) in state.iter_mut().zip(row) {
        *digits ^= direction;
    }
}

/// Number of points in `out`.
fn point_count(out: &[f64], dim: usize) -> u64 {
    assert!(
        out.len().is_multiple_of(dim),
        "the length of out must be a multiple of the dimension"
    );
    (out.len() / dim) as u64
}

/// Direction numbers of the first `dim` dimensions, as 32 rows of `dim`
/// numbers. The most significant bit of a number is the first binary digit.
fn directions(dim: usize) -> Vec<u32> {
    let mut rows = vec![0; 32 * dim];
    for k in 0..32 {
        rows[k * dim] = 1 << (31 - k);
    }
    let mut initial = INITIAL_NUMBERS.as_slice();
    for (j, &(degree, coefficients)) in (1..dim).zip(&POLYNOMIALS) {
        let s = usize::from(degree);
        let (numbers, rest) = initial.split_at(s);
        initial = rest;

        let mut v = [0_u32; 32];
        for (k, m) in numbers.iter().enumerate() {
            v[k] = u32::from(*m) << (31 - k);
        }
        for k in s..32 {
            v[k] = v[k - s] ^ (v[k - s] >> s);
            for i in 1..s {
                if coefficients >> (s - 1 - i) & 1 == 1 {
                    v[k] ^= v[k - i];
                }
            }
        }
        for (k, direction) in v.into_iter().enumerate() {
            rows[k * dim + j] = direction;
        }
    }
    rows
}

/// Halton sequence: coordinate `j` is the van der Corput sequence in the base
/// of prime number `j`.
///
/// Unlike [`Sobol`], it has no preferred number of points. Use it up to about
/// 10 dimensions.
///
/// ```
/// use integrate::qmc::Halton;
///
/// let mut points = [0.0; 3 * 2];
/// Halton::new(2)?.fill(&mut points);
/// assert_eq!(points, [0.0, 0.0, 1.0 / 2.0, 1.0 / 3.0, 1.0 / 4.0, 2.0 / 3.0]);
/// # Ok::<(), integrate::IntegrateError>(())
/// ```
#[derive(Debug, Clone)]
pub struct Halton {
    bases: Vec<u64>,
    /// Shift of each dimension, 0 for the plain sequence.
    shifts: Vec<f64>,
    /// Number of the next point.
    index: u64,
}

impl Halton {
    /// Creates the plain sequence. Its first point is the origin, and its
    /// coordinates are in $[0, 1)$.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidDimension`] if `dim` is 0.
    pub fn new(dim: usize) -> Result<Self, IntegrateError> {
        if dim == 0 {
            return Err(IntegrateError::InvalidDimension);
        }
        Ok(Self {
            bases: primes(dim),
            shifts: vec![0.0; dim],
            index: 0,
        })
    }

    /// Creates the sequence with a random shift, modulo 1, in each dimension
    /// (Cranley-Patterson rotation).
    ///
    /// Each point is uniformly distributed over the unit cube.
    ///
    /// # Errors
    ///
    /// Returns [`IntegrateError::InvalidDimension`] if `dim` is 0.
    pub fn shifted(dim: usize, seed: u64) -> Result<Self, IntegrateError> {
        let mut sequence = Self::new(dim)?;
        for (j, shift) in sequence.shifts.iter_mut().enumerate() {
            *shift = (split_mix(seed, j) >> 11) as f64 * (f64::EPSILON / 2.0);
        }
        Ok(sequence)
    }

    /// Moves `n` points forward without generating them.
    ///
    /// # Panics
    ///
    /// Panics if the number of the next point overflows a `u64`.
    pub fn advance(&mut self, n: u64) {
        self.index = self
            .index
            .checked_add(n)
            .expect("the number of the next point overflows u64");
    }

    /// Writes the next `out.len() / dim` points to `out`, one point after the
    /// other.
    ///
    /// # Panics
    ///
    /// Panics if `out.len()` is not a multiple of the dimension, or if the
    /// number of the next point overflows a `u64`.
    pub fn fill(&mut self, out: &mut [f64]) {
        let dim = self.bases.len();
        let first = self.index;
        self.advance(point_count(out, dim));
        for (index, point) in (first..self.index).zip(out.chunks_exact_mut(dim)) {
            for ((x, base), shift) in point.iter_mut().zip(&self.bases).zip(&self.shifts) {
                let shifted = radical_inverse(index, *base) + shift;
                *x = if shifted >= 1.0 {
                    shifted - 1.0
                } else {
                    shifted
                };
            }
        }
    }
}

/// Mirrors the digits of `index` in `base` at the point: 6 = 110 in base 2
/// gives 0.011 = 3/8.
fn radical_inverse(mut index: u64, base: u64) -> f64 {
    // Exact, with a single rounding in the division, as long as the mirrored
    // number is below 2^53.
    let (mut mirrored, mut scale) = (0.0, 1.0);
    let base_float = base as f64;
    while index > 0 {
        mirrored = mirrored * base_float + (index % base) as f64;
        scale *= base_float;
        index /= base;
    }
    // Below 1, even if a huge index rounds up.
    (mirrored / scale).min(1.0 - f64::EPSILON / 2.0)
}

/// The first `count` prime numbers.
fn primes(count: usize) -> Vec<u64> {
    let mut primes: Vec<u64> = Vec::with_capacity(count);
    let mut candidate = 2;
    while primes.len() < count {
        let is_prime = primes
            .iter()
            .take_while(|p| *p * *p <= candidate)
            .all(|p| !candidate.is_multiple_of(*p));
        if is_prime {
            primes.push(candidate);
        }
        candidate += 1;
    }
    primes
}
