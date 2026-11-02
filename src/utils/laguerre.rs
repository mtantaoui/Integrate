//! Gauss-Laguerre nodes and weights.

use num::Float;

use super::polynomial_roots::{cast, find_root, inverse_square, recurrence, Eval};

/// Returns `(zeros, weights)` for the $n$-point Gauss-Laguerre quadrature
/// rule, zeros in ascending order.
///
/// $L_n$ is evaluated with the three-term recurrence
/// $$j\\,L_j(x) = (2j - 1 - x)\\,L_{j-1}(x) - (j - 1)\\,L_{j-2}(x),$$
/// and $L_n'(x) = n\\,(L_n(x) - L_{n-1}(x)) / x$. Each zero is found by
/// Newton's method, smallest first, from a guess extrapolated from the zeros
/// already found, and the weights are
/// $$w_i = \frac{1}{x_i\\, L_n'(x_i)^2}.$$
///
/// Everything is computed in `f64` and nothing overflows for any $n$;
/// weights smaller than the smallest `f64` underflow to zero.
pub fn roots_laguerre<F: Float>(n: usize) -> (Vec<F>, Vec<F>) {
    let (zeros, weights) = laguerre_f64(n);
    (cast(zeros), cast(weights))
}

fn laguerre_f64(n: usize) -> (Vec<f64>, Vec<f64>) {
    let nf = n as f64;

    // L_j = (c_j - x / j) L_{j-1} - d_j L_{j-2}, with c_j = (2j - 1) / j and
    // d_j = (j - 1) / j (no division in the hot loop).
    let coeffs: Vec<[f64; 3]> = (1..=n)
        .map(|j| {
            let jf = j as f64;
            [(2.0 * jf - 1.0) / jf, 1.0 / jf, (jf - 1.0) / jf]
        })
        .collect();

    // L_n(x), L_n'(x) and the number of zeros of L_n smaller than x.
    let eval = |x: f64| {
        let t = recurrence(1.0, &coeffs, |&[c, inv_j, d], p, p_prev| {
            (c - x * inv_j) * p - d * p_prev
        });
        Eval {
            p: t.p,
            dp: nf * (t.p - t.p_prev) / x,
            log_scale: t.log_scale,
            count: t.sign_changes,
        }
    };

    let mut zeros: Vec<f64> = Vec::with_capacity(n);
    let mut weights = Vec::with_capacity(n);
    for i in 0..n {
        let z = &zeros;
        // The first three guesses come from Numerical Recipes (`gaulag`);
        // later ones extrapolate the spacing of the previous three zeros,
        // which varies smoothly (within ~0.2 spacing).
        let guess = match i {
            0 => 3.0 / (1.0 + 2.4 * nf),
            1 => z[0] + 15.0 / (1.0 + 2.5 * nf),
            2 => z[1] + (1.0 + 2.55) / 1.9 * (z[1] - z[0]),
            _ => {
                let (d1, d2) = (z[i - 1] - z[i - 2], z[i - 2] - z[i - 3]);
                z[i - 1] + d1 * d1 / d2
            }
        };
        // All zeros are positive.
        let anchor = z.last().copied().unwrap_or(0.0);
        let (x, e) = find_root("Gauss-Laguerre", anchor, guess, z, eval);
        zeros.push(x);
        weights.push(inverse_square(e.dp, e.log_scale) / x);
    }

    (zeros, weights)
}

#[cfg(test)]
mod laguerre_tests {
    use super::*;

    // computed using scipy roots_laguerre
    const FIRST_100_LAGUERRE_ROOTS: [f64; 100] = [
        374.984113,
        355.261312,
        339.435102,
        325.691263,
        313.329534,
        301.985855,
        291.440134,
        281.546328,
        272.20117,
        263.328168,
        254.868629,
        246.776241,
        239.01363,
        231.550068,
        224.359895,
        217.421393,
        210.715973,
        204.22756,
        197.942133,
        191.847369,
        185.93236,
        180.187391,
        174.603761,
        169.17364,
        163.889946,
        158.746249,
        153.736688,
        148.855901,
        144.09897,
        139.461365,
        134.938905,
        130.527723,
        126.224231,
        122.025092,
        117.927199,
        113.927651,
        110.023736,
        106.212911,
        102.492795,
        98.861146,
        95.3158573,
        91.8549433,
        88.4765308,
        85.1788512,
        81.9602322,
        78.8190913,
        75.7539295,
        72.7633254,
        69.8459306,
        67.0004645,
        64.2257101,
        61.5205103,
        58.883764,
        56.314423,
        53.8114889,
        51.3740103,
        49.0010802,
        46.6918335,
        44.4454451,
        42.2611275,
        40.1381291,
        38.0757324,
        36.0732524,
        34.1300351,
        32.245456,
        30.4189188,
        28.6498542,
        26.9377187,
        25.2819939,
        23.6821848,
        22.1378194,
        20.648448,
        19.2136416,
        17.8329919,
        16.5061105,
        15.2326276,
        14.0121922,
        12.8444712,
        11.7291485,
        10.6659251,
        9.65451824,
        8.69466111,
        7.78610238,
        6.92860583,
        6.12195003,
        5.36592799,
        4.66034684,
        4.00502758,
        3.39980483,
        2.84452654,
        2.33905385,
        1.88326083,
        1.47703433,
        1.12027384,
        0.812891284,
        0.554810938,
        0.345969181,
        0.186314102,
        0.075803612,
        0.014386147,
    ];

    const FIRST_100_LAGUERRE_WEIGHTS: [f64; 100] = [
        3.24656516e-162,
        8.90503141e-154,
        5.6260373e-147,
        4.64686301e-141,
        9.8824946e-136,
        7.71361149e-131,
        2.73996547e-126,
        5.11064048e-122,
        5.53964175e-118,
        3.7620973e-114,
        1.69596926e-110,
        5.31213273e-107,
        1.19948442e-103,
        2.01265479e-100,
        2.57396151e-97,
        2.56339222e-94,
        2.02484835e-91,
        1.28896375e-88,
        6.70480123e-86,
        2.88487552e-83,
        1.03790059e-80,
        3.15247255e-78,
        8.15375261e-76,
        1.80985953e-73,
        3.47185478e-71,
        5.79263076e-69,
        8.45495649e-67,
        1.08536745e-64,
        1.23137657e-62,
        1.24023504e-60,
        1.11356697e-58,
        8.94733725e-57,
        6.4562691e-55,
        4.19774702e-53,
        2.46681069e-51,
        1.3139812e-49,
        6.36127057e-48,
        2.8060375e-46,
        1.1304819e-44,
        4.168864e-43,
        1.41013923e-41,
        4.38379098e-40,
        1.254833e-38,
        3.3130638e-37,
        8.08163234e-36,
        1.8242002e-34,
        3.81586014e-33,
        7.40742896e-32,
        1.33620942e-30,
        2.24264627e-29,
        3.50627215e-28,
        5.11236982e-27,
        6.95919878e-26,
        8.85323177e-25,
        1.05359406e-23,
        1.17402171e-22,
        1.22600701e-21,
        1.20084697e-20,
        1.10409452e-19,
        9.53624945e-19,
        7.7430891e-18,
        5.91443247e-17,
        4.2526129e-16,
        2.88011506e-15,
        1.83835018e-14,
        1.10649802e-13,
        6.28352496e-13,
        3.36821417e-12,
        1.70506256e-11,
        8.15479892e-11,
        3.6863292e-10,
        1.57560032e-09,
        6.36971137e-09,
        2.43642586e-08,
        8.8200584e-08,
        3.02263874e-07,
        9.8083359e-07,
        3.01426749e-06,
        8.77430976e-06,
        2.41957523e-05,
        6.32108705e-05,
        0.000156452074,
        0.000366854837,
        0.000814871592,
        0.00171431974,
        0.00341497999,
        0.006438951,
        0.0114854424,
        0.0193678281,
        0.0308463086,
        0.0463401336,
        0.0655510093,
        0.0870966385,
        0.108314112,
        0.125407091,
        0.13404334,
        0.130356613,
        0.112115103,
        0.0796767462,
        0.0363926059,
    ];

    #[test]
    fn matches_scipy_n100() {
        // The tables have 9 significant digits and list the zeros in descending order.
        let (zeros, weights) = roots_laguerre::<f64>(100);
        let rel = |a: f64, b: f64| ((a - b) / b).abs();
        for (i, (x, w)) in zeros.iter().zip(&weights).rev().enumerate() {
            assert!(rel(*x, FIRST_100_LAGUERRE_ROOTS[i]) < 1e-8, "x[{i}] = {x}");
            assert!(
                rel(*w, FIRST_100_LAGUERRE_WEIGHTS[i]) < 1e-8,
                "w[{i}] = {w}"
            );
        }
    }

    #[test]
    fn reference_values_n5() {
        // scipy.special.roots_laguerre(5)
        let x = [
            0.263_560_319_718_140_87,
            1.413_403_059_106_516_8,
            3.596_425_771_040_722,
            7.085_810_005_858_837,
            12.640_800_844_275_783,
        ];
        let w = [
            0.521_755_610_582_808_7,
            0.398_666_811_083_176,
            0.075_942_449_681_707_6,
            0.003_611_758_679_922_048_3,
            2.336_997_238_577_623e-5,
        ];
        let (zeros, weights) = roots_laguerre::<f64>(5);
        for i in 0..5 {
            assert!(
                ((zeros[i] - x[i]) / x[i]).abs() < 1e-14,
                "x[{i}] = {}",
                zeros[i]
            );
            assert!(
                ((weights[i] - w[i]) / w[i]).abs() < 1e-13,
                "w[{i}] = {}",
                weights[i]
            );
        }
    }

    #[test]
    fn moments_are_exact() {
        // sum_i w_i x_i^k = k!, exact for k < 2n.
        for n in [1_usize, 2, 3, 4, 5, 10, 20, 50, 100, 200, 500, 1000, 2000] {
            let (x, w) = roots_laguerre::<f64>(n);
            assert!(x.windows(2).all(|p| p[0] < p[1]), "n={n}: zeros not sorted");
            let mut exact = 1.0;
            for k in 0..(2 * n as i32).min(8) {
                if k > 0 {
                    exact *= k as f64;
                }
                let sum: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(k)).sum();
                assert!(
                    ((sum - exact) / exact).abs() < 1e-12,
                    "n={n} k={k}: {sum} vs {exact}"
                );
            }
        }
    }
}
