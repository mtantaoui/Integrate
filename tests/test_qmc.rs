use integrate::{
    qmc::{qmc_integrate, Halton, Sobol},
    IntegrateError,
};

const TWO_32: f64 = 4_294_967_296.0;

fn sobol(dim: usize, n: usize) -> Vec<f64> {
    let mut points = vec![f64::NAN; dim * n];
    Sobol::new(dim).unwrap().fill(&mut points);
    points
}

fn scrambled(dim: usize, seed: u64, n: usize) -> Vec<f64> {
    let mut points = vec![f64::NAN; dim * n];
    Sobol::scrambled(dim, seed).unwrap().fill(&mut points);
    points
}

/// Asserts that every interval of length `1 / n` contains exactly one of the
/// `n` values.
fn assert_stratified(values: impl Iterator<Item = f64>, n: usize, context: &str) {
    let mut seen = vec![false; n];
    let mut count = 0;
    for x in values {
        assert!((0.0..1.0).contains(&x), "{context}: {x}");
        let cell = (x * n as f64) as usize;
        assert!(!seen[cell], "{context}: two points in interval {cell}");
        seen[cell] = true;
        count += 1;
    }
    assert_eq!(count, n, "{context}");
}

/// Output of Joe and Kuo's program `sobol.cc` for `new-joe-kuo-6.21201`.
#[test]
fn sobol_matches_the_program_of_joe_and_kuo() {
    #[rustfmt::skip]
    let first = [
        0.0, 0.0, 0.0, 0.0, 0.0,
        0.5, 0.5, 0.5, 0.5, 0.5,
        0.75, 0.25, 0.25, 0.25, 0.75,
        0.25, 0.75, 0.75, 0.75, 0.25,
        0.375, 0.375, 0.625, 0.875, 0.375,
        0.875, 0.875, 0.125, 0.375, 0.875,
        0.625, 0.125, 0.875, 0.625, 0.625,
        0.125, 0.625, 0.375, 0.125, 0.125,
        0.1875, 0.3125, 0.9375, 0.4375, 0.5625,
        0.6875, 0.8125, 0.4375, 0.9375, 0.0625,
    ];
    assert_eq!(sobol(5, 10), first);

    // FNV-1a hash, by words, of the first 4096 points in all 1024 dimensions.
    let hash = sobol(1024, 4096)
        .into_iter()
        .fold(0xCBF2_9CE4_8422_2325_u64, |hash, x| {
            (hash ^ (x * TWO_32) as u64).wrapping_mul(0x0100_0000_01B3)
        });
    assert_eq!(hash, 0x6DE3_3567_A622_2325);
}

#[test]
fn sobol_projections_are_stratified() {
    const DIM: usize = 1024;
    for m in [0, 1, 5, 10] {
        let n = 1 << m;
        for (points, name) in [
            (sobol(DIM, n), "plain"),
            (scrambled(DIM, 7, n), "scrambled"),
        ] {
            for j in 0..DIM {
                let projection = points.iter().skip(j).step_by(DIM).copied();
                assert_stratified(projection, n, &format!("{name}, n={n}, dimension {j}"));
            }
        }
    }
}

/// In the first two dimensions, every box with sides `2^-k` and `2^-(m-k)`
/// contains exactly one of the first `2^m` points.
#[test]
fn sobol_is_stratified_in_two_dimensions() {
    let m = 10;
    let n = 1 << m;
    for (points, name) in [(sobol(2, n), "plain"), (scrambled(2, 7, n), "scrambled")] {
        for k in 0..=m {
            let (columns, rows) = ((1 << k) as f64, (1 << (m - k)) as f64);
            let boxes = points
                .as_chunks::<2>()
                .0
                .iter()
                .map(|p| ((p[0] * columns).floor() * rows + (p[1] * rows).floor()) / n as f64);
            assert_stratified(boxes, n, &format!("{name}, k={k}"));
        }
    }
}

/// These values are part of the public interface. They were computed with a
/// separate implementation, in Python.
#[test]
fn points_for_a_seed_never_change() {
    #[rustfmt::skip]
    let digits = [
        1_989_838_936.0, 4_052_969_782.0, 4_022_060_267.0,
        2_480_915_880.0, 1_785_485_420.0, 1_452_586_346.0,
        3_781_168_448.0, 2_496_311_983.0, 2_643_552_260.0,
        858_038_136.0, 224_780_462.0, 538_000_949.0,
    ];
    assert_eq!(scrambled(3, 42, 4), digits.map(|k: f64| (k + 0.5) / TWO_32));

    #[rustfmt::skip]
    let shifted = [
        0.741_564_878_771_823_3, 0.159_910_392_876_920_1, 0.278_601_130_255_138_66,
        0.241_564_878_771_823_2, 0.493_243_726_210_253_4, 0.478_601_130_255_138_7,
        0.991_564_878_771_823_3, 0.826_577_059_543_586_7, 0.678_601_130_255_138_7,
        0.491_564_878_771_823_2, 0.271_021_503_988_031_2, 0.878_601_130_255_138_6,
    ];
    let mut points = [0.0; 4 * 3];
    Halton::shifted(3, 42).unwrap().fill(&mut points);
    assert_eq!(points, shifted);
}

/// Computed with exact fractions.
#[test]
fn halton_matches_exact_values() {
    #[rustfmt::skip]
    let expected = [
        (999, [
            0.905_273_437_5, 0.014_174_668_495_656_15, 0.995_52, 0.773_427_738_442_315_7,
            0.840_721_262_208_865_6, 0.913_518_434_228_493_4, 0.789_537_960_512_924_9,
            0.618_020_119_550_954_9, 0.472_671_981_589_545_5, 0.454_262_167_370_535_9,
        ]),
        (123_456_789, [
            0.658_994_369_208_812_7, 0.105_975_311_491_592_28, 0.894_477_668_352,
            0.192_206_471_866_850_2, 0.462_236_593_780_315_56, 0.120_426_751_709_894_23,
            0.067_814_629_307_435_52, 0.765_178_849_669_393_1, 0.508_189_328_332_401_9,
            0.676_555_721_324_853_8,
        ]),
    ];
    for (index, expected) in expected {
        let mut halton = Halton::new(10).unwrap();
        halton.advance(index);
        let mut point = [0.0; 10];
        halton.fill(&mut point);
        assert_eq!(point, expected, "point {index}");
    }
}

#[test]
fn halton_projections_are_stratified() {
    // The first base^k points, one per interval of length base^-k.
    for (j, n) in [(0, 1024), (1, 729), (2, 625), (3, 343)] {
        let mut points = vec![0.0; 4 * n];
        Halton::new(4).unwrap().fill(&mut points);
        let projection = points.iter().skip(j).step_by(4);
        // Half an interval away from the ends, to be safe from rounding.
        let centered = projection.map(|x| x + 0.5 / n as f64);
        assert_stratified(centered, n, &format!("dimension {j}"));
    }
}

#[test]
fn huge_halton_indices_stay_in_the_unit_cube() {
    let mut halton = Halton::new(100).unwrap();
    halton.advance(u64::MAX - 10);
    let mut points = vec![0.0; 10 * 100];
    halton.fill(&mut points);
    assert!(points.iter().all(|x| (0.0..1.0).contains(x)));
}

#[test]
fn advance_and_split_fills_match_one_fill() {
    const DIM: usize = 5;
    const N: usize = 300;
    macro_rules! check {
        ($sequence:expr, $name:expr) => {
            let start = $sequence;
            let mut all = vec![0.0; N * DIM];
            start.clone().fill(&mut all);
            for k in [0, 1, 2, 63, 64, 255, 256, 299] {
                let mut points = vec![0.0; (N - k) * DIM];
                let mut sequence = start.clone();
                sequence.advance(k as u64);
                sequence.fill(&mut points);
                assert_eq!(points, all[k * DIM..], "{}: advance({k})", $name);

                let mut points = vec![0.0; N * DIM];
                let (head, tail) = points.split_at_mut(k * DIM);
                let mut sequence = start.clone();
                sequence.fill(head);
                sequence.fill(tail);
                assert_eq!(points, all, "{}: split at {k}", $name);
            }
        };
    }
    check!(Sobol::new(DIM).unwrap(), "sobol");
    check!(Sobol::scrambled(DIM, 3).unwrap(), "scrambled sobol");
    check!(Halton::new(DIM).unwrap(), "halton");
    check!(Halton::shifted(DIM, 3).unwrap(), "shifted halton");
}

#[test]
fn seeds_and_dimensions_give_different_points() {
    assert_eq!(scrambled(3, 1, 64), scrambled(3, 1, 64));
    assert_ne!(scrambled(3, 1, 64), scrambled(3, 2, 64));
    // Adding dimensions keeps the first ones.
    let (small, large) = (scrambled(3, 1, 64), scrambled(10, 1, 64));
    for (a, b) in small
        .as_chunks::<3>()
        .0
        .iter()
        .zip(large.as_chunks::<10>().0.iter())
    {
        assert_eq!(a, &b[..3]);
    }
}

/// $\int \prod_j (1 + (x_j - 1/2))\,dx = 1$ in 5 dimensions.
fn mean_of_product(points: &[f64]) -> f64 {
    let products = points
        .as_chunks::<5>()
        .0
        .iter()
        .map(|p| p.iter().map(|x| 0.5 + x).product::<f64>());
    products.sum::<f64>() * 5.0 / points.len() as f64
}

#[test]
fn errors_fall_close_to_one_over_n() {
    // Root mean square error over 64 seeds, for n and 16 n points.
    let rms = |n: usize, points: &dyn Fn(u64, usize) -> Vec<f64>| {
        let square = |seed| (mean_of_product(&points(seed, n)) - 1.0).powi(2);
        ((0..64).map(square).sum::<f64>() / 64.0).sqrt()
    };
    let halton = |seed, n: usize| {
        let mut points = vec![0.0; 5 * n];
        Halton::shifted(5, seed).unwrap().fill(&mut points);
        points
    };
    // Random points would only gain a factor of 4.
    let ratio = rms(256, &|s, n| scrambled(5, s, n)) / rms(4096, &|s, n| scrambled(5, s, n));
    assert!(ratio > 12.0, "sobol: {ratio}");
    let ratio = rms(256, &halton) / rms(4096, &halton);
    assert!(ratio > 8.0, "halton: {ratio}");
}

/// With exact Owen scrambling, the error for a smooth function is
/// $\sqrt{\int f'^2 / 12}\, n^{-3/2}$ in one dimension.
#[test]
fn scrambling_has_the_variance_of_owen_scrambling() {
    let n = 256;
    let exact = 1.0_f64.exp() - 1.0;
    let square = |seed| {
        let sum: f64 = scrambled(1, seed, n).iter().map(|x| x.exp()).sum();
        (sum / n as f64 - exact).powi(2)
    };
    let seeds = 4000;
    let rms = ((0..seeds).map(square).sum::<f64>() / seeds as f64).sqrt();
    let slope = (2.0_f64.exp() - 1.0) / 2.0;
    let expected = (slope / 12.0).sqrt() / (n as f64).powf(1.5);
    assert!((rms / expected - 1.0).abs() < 0.06, "{rms} vs {expected}");
}

#[test]
fn invalid_dimensions() {
    let error = Some(IntegrateError::InvalidDimension);
    for dim in [0, 1025, usize::MAX] {
        assert_eq!(Sobol::new(dim).err(), error);
        assert_eq!(Sobol::scrambled(dim, 1).err(), error);
    }
    assert_eq!(Halton::new(0).err(), error);
    assert_eq!(Halton::shifted(0, 1).err(), error);
}

#[test]
fn the_last_point_can_be_used() {
    let mut sobol = Sobol::new(3).unwrap();
    sobol.advance((1 << 32) - 1);
    let mut point = [f64::NAN; 3];
    sobol.fill(&mut point);
    // Only the last digit of the Gray code of 2^32 - 1 is 1.
    assert_eq!(point[0], 1.0 / TWO_32);
    // Nothing is left, which is fine as long as nothing is asked for.
    sobol.fill(&mut []);
    sobol.advance(0);
}

#[test]
#[should_panic(expected = "at most 2^32 points")]
fn sobol_fill_past_the_end_panics() {
    let mut sobol = Sobol::new(1).unwrap();
    sobol.advance((1 << 32) - 1);
    sobol.fill(&mut [0.0; 2]);
}

#[test]
#[should_panic(expected = "at most 2^32 points")]
fn sobol_advance_past_the_end_panics() {
    let mut sobol = Sobol::new(1).unwrap();
    sobol.advance(1);
    sobol.advance(1 << 32);
}

#[test]
#[should_panic(expected = "multiple of the dimension")]
fn sobol_length_mismatch_panics() {
    Sobol::new(3).unwrap().fill(&mut [0.0; 4]);
}

#[test]
#[should_panic(expected = "multiple of the dimension")]
fn halton_length_mismatch_panics() {
    Halton::new(3).unwrap().fill(&mut [0.0; 4]);
}

/// SplitMix64, as specified in the documentation of the module.
fn split_mix(state: u64, i: u64) -> u64 {
    let z = state.wrapping_add((i + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[test]
fn integrate_is_the_mean_over_documented_seeds() {
    let f = |p: &[f64]| (p[0] * p[1]).exp() + p[2];
    let bounds = [(0.0, 1.0), (-1.0, 1.0), (2.0, 5.0)];
    // Below, equal to and above the number of points generated at a time.
    for n in [1, 2, 64, 256, 1024] {
        let means: Vec<f64> = (0..5)
            .map(|r| {
                let points = scrambled(3, split_mix(42, r), n);
                let sum: f64 = points
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|u| f(&[u[0], -1.0 + 2.0 * u[1], 2.0 + 3.0 * u[2]]))
                    .sum();
                6.0 * (sum / n as f64)
            })
            .collect();
        let mean = means.iter().sum::<f64>() / 5.0;
        let variance = means.iter().map(|m| (m - mean).powi(2)).sum::<f64>() / 4.0;

        let (estimate, error) = qmc_integrate(f, &bounds, n, 5, 42).unwrap();
        assert!((estimate - mean).abs() < 1e-13, "n={n}");
        assert!((error - (variance / 5.0).sqrt()).abs() < 1e-13, "n={n}");
    }
}

#[test]
fn integrate_evaluates_each_point_once_inside_the_box() {
    let mut calls = 0;
    let f = |p: &[f64]| {
        calls += 1;
        assert!(-3.0 < p[0] && p[0] < -1.0 && 10.0 < p[1] && p[1] < 10.5);
        1.0
    };
    let result = qmc_integrate(f, &[(-1.0, -3.0), (10.0, 10.5)], 512, 3, 1);
    assert_eq!(result, Ok((-1.0, 0.0)));
    assert_eq!(calls, 512 * 3);
}

#[test]
fn integrate_reversed_limits_change_the_sign() {
    let f = |p: &[f64]| (p[0] - p[1]).exp();
    let run = |bounds: [(f64, f64); 2]| qmc_integrate(f, &bounds, 64, 4, 9).unwrap();
    let (value, error) = run([(0.0, 1.0), (2.0, 3.5)]);
    assert_eq!(run([(1.0, 0.0), (2.0, 3.5)]), (-value, error));
    assert_eq!(run([(1.0, 0.0), (3.5, 2.0)]), (value, error));
}

#[test]
fn integrate_error_estimate_is_reliable() {
    // Mean of the integral over 8 dimensions of a smooth function, in total
    // 2^8 * 16 evaluations.
    let f = |p: &[f64]| p.iter().map(|x| 1.0 + 0.5 * (x - 0.5)).product::<f64>();
    let bounds = [(0.0, 1.0); 8];
    let runs = 400;
    let covered = (0..runs)
        .filter(|seed| {
            let (value, error) = qmc_integrate(f, &bounds, 256, 16, *seed).unwrap();
            assert!(error > 0.0 && error < 1e-3, "{error}");
            // 95% quantile of the t distribution with 15 degrees of freedom.
            (value - 1.0).abs() < 2.131 * error
        })
        .count();
    let coverage = covered as f64 / runs as f64;
    assert!((0.91..0.985).contains(&coverage), "{coverage}");
}

#[test]
fn integrate_errors() {
    let f = |_: &[f64]| panic!("must not be called");
    let unit = [(0.0, 1.0); 2];
    let run = |bounds: &[(f64, f64)], n, r| qmc_integrate(f, bounds, n, r, 1);

    let error = Err(IntegrateError::InvalidDimension);
    assert_eq!(run(&[], 16, 4), error);
    assert_eq!(run(&[(0.0, 1.0); 1025], 16, 4), error);

    let error = Err(IntegrateError::InvalidOrder);
    for n in [0, 3, 1000, usize::MAX] {
        assert_eq!(run(&unit, n, 4), error, "n={n}");
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(run(&unit, 1 << 33, 4), error);
    assert_eq!(run(&unit, 16, 0), error);
    assert_eq!(run(&unit, 16, 1), error);

    let error = Err(IntegrateError::InvalidLimits);
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for bad in [(0.0, inf), (-inf, 0.0), (inf, inf), (nan, 1.0), (0.0, nan)] {
        assert_eq!(run(&[(0.0, 1.0), bad], 16, 4), error, "{bad:?}");
        // Checked before equal limits.
        assert_eq!(run(&[(2.0, 2.0), bad], 16, 4), error, "{bad:?}");
    }

    assert_eq!(run(&[(0.0, 1.0), (2.0, 2.0)], 16, 4), Ok((0.0, 0.0)));
}

#[test]
fn integrate_nan_integrand() {
    // NaN at a single point.
    let mut calls = 0;
    let f = |_: &[f64]| {
        calls += 1;
        if calls == 20 {
            f64::NAN
        } else {
            1.0
        }
    };
    let (value, error) = qmc_integrate(f, &[(0.0, 1.0)], 16, 4, 1).unwrap();
    assert!(value.is_nan() && error.is_nan());
}
