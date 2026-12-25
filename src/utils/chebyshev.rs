//! Gauss-Chebyshev nodes and weights.

use std::f64::consts::PI;

/// Returns `(zeros, weights)` for the $n$-point Gauss-Chebyshev quadrature
/// rule of the **first kind** (weight function $w(x) = 1/\sqrt{1-x^2}$),
/// zeros in ascending order.
///
/// The zeros of $T_n$ are $\cos\frac{(2k-1)\pi}{2n}$, computed here as
/// $$x_i = \sin\frac{(2i + 1 - n)\pi}{2n}, \quad i = 0, \ldots, n-1,$$
/// which is exactly symmetric about 0. The weights are all $\pi/n$.
pub fn roots_first_kind_chebyshev(n: usize) -> (Vec<f64>, Vec<f64>) {
    let nf = n as f64;
    let zeros = (0..n).map(|i| (centered(i, n) * PI / (2.0 * nf)).sin());
    (zeros.collect(), vec![PI / nf; n])
}

/// Returns `(zeros, weights)` for the $n$-point Gauss-Chebyshev quadrature
/// rule of the **second kind** (weight function $w(x) = \sqrt{1-x^2}$),
/// zeros in ascending order.
///
/// The zeros of $U_n$ are $\cos\frac{k\pi}{n+1}$, computed here as
/// $$x_i = \sin\frac{(2i + 1 - n)\pi}{2(n+1)}, \quad i = 0, \ldots, n-1,$$
/// which is exactly symmetric about 0. The weights are
/// $$w_i = \frac{\pi}{n+1} \sin^2\frac{(i+1)\pi}{n+1}.$$
pub fn roots_second_kind_chebyshev(n: usize) -> (Vec<f64>, Vec<f64>) {
    let np1 = n as f64 + 1.0;
    let zeros = (0..n).map(|i| (centered(i, n) * PI / (2.0 * np1)).sin());
    let weights = (0..n).map(|i| {
        // Symmetric in i <-> n - 1 - i; the smaller angle is the accurate one.
        let k = (i + 1).min(n - i) as f64;
        PI / np1 * (k * PI / np1).sin().powi(2)
    });
    (zeros.collect(), weights.collect())
}

/// $2i + 1 - n$: twice the signed distance of index `i` from the middle.
fn centered(i: usize, n: usize) -> f64 {
    (2 * i + 1) as f64 - n as f64
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_8, PI};

    use super::*;

    const EPSILON: f64 = 1e-15;

    const T1_ZEROS: [f64; 1] = [6.123_233_995_736_766E-17];
    const T2_ZEROS: [f64; 2] = [-0.7071067811865475, 0.7071067811865475];
    const T4_ZEROS: [f64; 4] = [
        -0.9238795325112867,
        -0.3826834323650897,
        0.3826834323650898,
        0.9238795325112867,
    ];
    const T8_ZEROS: [f64; 8] = [
        -0.9807852804032304,
        -0.8314696123025453,
        -0.555_570_233_019_602,
        -0.1950903220161282,
        0.1950903220161283,
        0.5555702330196023,
        0.8314696123025452,
        0.9807852804032304,
    ];
    const T16_ZEROS: [f64; 16] = [
        -0.9951847266721968,
        -0.9569403357322088,
        -0.8819212643483549,
        -0.773_010_453_362_737,
        -0.6343932841636454,
        -0.4713967368259977,
        -0.2902846772544622,
        -9.801_714_032_956_065E-2,
        9.801_714_032_956_077E-2,
        0.2902846772544623,
        0.4713967368259978,
        0.6343932841636455,
        0.773_010_453_362_737,
        0.881_921_264_348_355,
        0.9569403357322088,
        0.9951847266721969,
    ];

    const T1_WEIGHTS: [f64; 1] = [PI];
    const T2_WEIGHTS: [f64; 2] = [FRAC_PI_2, FRAC_PI_2];
    const T4_WEIGHTS: [f64; 4] = [FRAC_PI_4, FRAC_PI_4, FRAC_PI_4, FRAC_PI_4];
    const T8_WEIGHTS: [f64; 8] = [
        FRAC_PI_8, FRAC_PI_8, FRAC_PI_8, FRAC_PI_8, FRAC_PI_8, FRAC_PI_8, FRAC_PI_8, FRAC_PI_8,
    ];
    const T16_WEIGHTS: [f64; 16] = [
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
        0.1963495408493621,
    ];

    const U1_ZEROS: [f64; 1] = [6.123_233_995_736_766E-17];
    const U2_ZEROS: [f64; 2] = [-0.4999999999999998, 0.5000000000000001];
    const U4_ZEROS: [f64; 4] = [
        -0.8090169943749473,
        -0.3090169943749473,
        0.3090169943749475,
        0.8090169943749475,
    ];
    const U8_ZEROS: [f64; 8] = [
        -0.9396926207859083,
        -0.7660444431189779,
        -0.4999999999999998,
        -0.1736481776669303,
        0.1736481776669304,
        0.5000000000000001,
        0.766_044_443_118_978,
        0.9396926207859084,
    ];
    const U16_ZEROS: [f64; 16] = [
        -0.9829730996839018,
        -0.9324722294043557,
        -0.850_217_135_729_614,
        -0.7390089172206593,
        -0.6026346363792563,
        -0.4457383557765379,
        -0.2736629900720829,
        -9.226_835_946_330_189E-2,
        9.226_835_946_330_202E-2,
        0.273_662_990_072_083,
        0.4457383557765384,
        0.6026346363792564,
        0.7390089172206592,
        0.8502171357296141,
        0.9324722294043558,
        0.9829730996839018,
    ];

    const U1_WEIGHTS: [f64; 1] = [FRAC_PI_2];

    const U2_WEIGHTS: [f64; 2] = [0.7853981633974484, 0.7853981633974481];

    const U4_WEIGHTS: [f64; 4] = [
        0.2170787134227061,
        0.5683194499747424,
        0.5683194499747423,
        0.217_078_713_422_706,
    ];

    const U8_WEIGHTS: [f64; 8] = [
        4.083_294_770_910_712E-2,
        0.1442256007956728,
        0.2617993877991495,
        0.338_540_227_093_519,
        0.338_540_227_093_519,
        0.2617993877991494,
        0.1442256007956728,
        4.083_294_770_910_708E-2,
    ];
    const U16_WEIGHTS: [f64; 16] = [
        6.239_551_412_252_139E-3,
        2.411_551_965_623_602E-2,
        5.121_365_616_644_202E-2,
        8.387_420_745_120_884E-2,
        0.1176861850811667,
        0.1480830941187536,
        0.170_959_663_563_356,
        0.1832262859480331,
        0.1832262859480331,
        0.170_959_663_563_356,
        0.1480830941187536,
        0.1176861850811666,
        8.387_420_745_120_885E-2,
        5.121_365_616_644_197E-2,
        2.411_551_965_623_597E-2,
        6.239_551_412_252_137E-3,
    ];

    fn check(
        roots: fn(usize) -> (Vec<f64>, Vec<f64>),
        expected_zeros: &[f64],
        expected_weights: &[f64],
    ) {
        let n = expected_zeros.len();
        let (zeros, weights) = roots(n);
        assert_eq!((zeros.len(), weights.len()), (n, n));
        for i in 0..n {
            assert!(
                (zeros[i] - expected_zeros[i]).abs() < EPSILON,
                "n={n} x[{i}] = {}",
                zeros[i]
            );
            assert!(
                (weights[i] - expected_weights[i]).abs() < EPSILON,
                "n={n} w[{i}] = {}",
                weights[i]
            );
        }
    }

    #[test]
    fn first_kind_reference_values() {
        check(roots_first_kind_chebyshev, &T1_ZEROS, &T1_WEIGHTS);
        check(roots_first_kind_chebyshev, &T2_ZEROS, &T2_WEIGHTS);
        check(roots_first_kind_chebyshev, &T4_ZEROS, &T4_WEIGHTS);
        check(roots_first_kind_chebyshev, &T8_ZEROS, &T8_WEIGHTS);
        check(roots_first_kind_chebyshev, &T16_ZEROS, &T16_WEIGHTS);
    }

    #[test]
    fn second_kind_reference_values() {
        check(roots_second_kind_chebyshev, &U1_ZEROS, &U1_WEIGHTS);
        check(roots_second_kind_chebyshev, &U2_ZEROS, &U2_WEIGHTS);
        check(roots_second_kind_chebyshev, &U4_ZEROS, &U4_WEIGHTS);
        check(roots_second_kind_chebyshev, &U8_ZEROS, &U8_WEIGHTS);
        check(roots_second_kind_chebyshev, &U16_ZEROS, &U16_WEIGHTS);
    }
}
