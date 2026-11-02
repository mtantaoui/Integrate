//! Gauss-Hermite nodes and weights.

use std::f64::consts::PI;

use num::Float;

use super::polynomial_roots::{cast, find_root, inverse_square, recurrence, Eval};

/// Returns `(zeros, weights)` for the $n$-point Gauss-Hermite quadrature rule,
/// zeros in ascending order.
///
/// Works with the orthonormal Hermite polynomials
/// $$\tilde p_{-1} = 0, \quad \tilde p_0 = \pi^{-1/4}, \quad
/// \tilde p_j(x) = x\sqrt{\tfrac{2}{j}}\\,\tilde p_{j-1}(x) - \sqrt{\tfrac{j-1}{j}}\\,\tilde p_{j-2}(x),$$
/// for which $\tilde p_n'(x) = \sqrt{2n}\\,\tilde p_{n-1}(x)$. Each positive
/// zero is found by Newton's method from an asymptotic initial guess (the
/// negative ones follow by symmetry), and the weights are
/// $$w_i = \frac{2}{\tilde p_n'(x_i)^2}.$$
///
/// Everything is computed in `f64` and nothing overflows for any $n$;
/// weights smaller than the smallest `f64` underflow to zero.
pub fn roots_hermite<F: Float>(n: usize) -> (Vec<F>, Vec<F>) {
    let (zeros, weights) = hermite_f64(n);
    (cast(zeros), cast(weights))
}

fn hermite_f64(n: usize) -> (Vec<f64>, Vec<f64>) {
    let nf = n as f64;

    // p_j = a_j x p_{j-1} - b_j p_{j-2}, with a_j = sqrt(2/j), b_j = sqrt((j-1)/j).
    let coeffs: Vec<[f64; 2]> = (1..=n)
        .map(|j| {
            let jf = j as f64;
            [(2.0 / jf).sqrt(), ((jf - 1.0) / jf).sqrt()]
        })
        .collect();
    let p0 = PI.powf(-0.25);
    let sqrt_2n = (2.0 * nf).sqrt();

    // p_n(x), p_n'(x) and the number of zeros of p_n greater than x.
    let eval = |x: f64| {
        let t = recurrence(p0, &coeffs, |&[a, b], p, p_prev| a * x * p - b * p_prev);
        Eval {
            p: t.p,
            dp: sqrt_2n * t.p_prev,
            log_scale: t.log_scale,
            count: t.sign_changes,
        }
    };

    // Positive zeros, largest first; initial guesses from Numerical Recipes
    // (`gauher`).
    let mut positive: Vec<f64> = Vec::with_capacity(n.div_ceil(2));
    let mut half_weights = Vec::with_capacity(n.div_ceil(2));
    for i in 0..n.div_ceil(2) {
        let z = &positive;
        let guess = match i {
            0 => (2.0 * nf + 1.0).sqrt() - 1.85575 * (2.0 * nf + 1.0).powf(-1.0 / 6.0),
            1 => z[0] - 1.14 * nf.powf(0.426) / z[0],
            2 => 1.86 * z[1] - 0.86 * z[0],
            3 => 1.91 * z[2] - 0.91 * z[1],
            _ => 2.0 * z[i - 1] - z[i - 2],
        };
        // Every zero is below sqrt(2n + 1); the bound only needs to be above
        // the largest one.
        let anchor = z.last().copied().unwrap_or((2.0 * nf + 2.0).sqrt());
        let (x, e) = find_root("Gauss-Hermite", anchor, guess, z, eval);
        positive.push(x);
        half_weights.push(2.0 * inverse_square(e.dp, e.log_scale));
    }

    // Mirror: ascending zeros are -positive (reversed order), then positive.
    // For odd n the middle zero 0 is the last positive one: skip its mirror.
    let skip = n % 2;
    let zeros = positive
        .iter()
        .map(|x| -x)
        .chain(positive.iter().rev().skip(skip).copied());
    let weights = half_weights
        .iter()
        .copied()
        .chain(half_weights.iter().rev().skip(skip).copied());
    (zeros.collect(), weights.collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// $\sum_i w_i x_i^{2k} = \Gamma(k + 1/2)$, exact for $2k < 2n$.
    fn even_moment(k: u32) -> f64 {
        (1..=k).fold(PI.sqrt(), |acc, j| acc * (j as f64 - 0.5))
    }

    #[test]
    fn reference_values_n5() {
        // scipy.special.roots_hermite(5)
        let x = [
            -2.020_182_870_456_085_6,
            -0.958_572_464_613_818_5,
            0.0,
            0.958_572_464_613_818_5,
            2.020_182_870_456_085_6,
        ];
        let w = [
            0.019_953_242_059_045_913,
            0.393_619_323_152_241_2,
            0.945_308_720_482_941_9,
            0.393_619_323_152_241_2,
            0.019_953_242_059_045_913,
        ];
        let (zeros, weights) = roots_hermite::<f64>(5);
        for i in 0..5 {
            assert!((zeros[i] - x[i]).abs() < 1e-15, "x[{i}] = {}", zeros[i]);
            assert!((weights[i] - w[i]).abs() < 1e-15, "w[{i}] = {}", weights[i]);
        }
    }

    #[test]
    fn moments_are_exact() {
        for n in [
            1_usize, 2, 3, 4, 5, 10, 20, 50, 100, 171, 200, 500, 1000, 2000,
        ] {
            let (x, w) = roots_hermite::<f64>(n);
            assert!(x.windows(2).all(|p| p[0] < p[1]), "n={n}: zeros not sorted");
            for k in 0..(n as u32).min(6) {
                let sum: f64 = x
                    .iter()
                    .zip(&w)
                    .map(|(x, w)| w * x.powi(2 * k as i32))
                    .sum();
                let exact = even_moment(k);
                assert!(
                    ((sum - exact) / exact).abs() < 1e-12,
                    "n={n} k={k}: {sum} vs {exact}"
                );
            }
        }
    }

    #[test]
    fn f32_nodes_and_weights() {
        let (x, w) = roots_hermite::<f32>(20);
        let sum: f32 = w.iter().sum();
        assert!((sum - PI.sqrt() as f32).abs() < 1e-6);
        assert!(x.iter().all(|x| x.is_finite()));
    }
}
