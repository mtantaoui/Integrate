use std::f64::consts::PI;

use integrate::{
    adaptive_quadrature::{
        adaptive_gauss_kronrod, AdaptiveOptions, AdaptiveResult, AdaptiveStatus,
    },
    batch::adaptive_gauss_kronrod_batch,
    gauss_kronrod::KronrodPoints,
};

const RULES: [KronrodPoints; 6] = [
    KronrodPoints::G7K15,
    KronrodPoints::G10K21,
    KronrodPoints::G15K31,
    KronrodPoints::G20K41,
    KronrodPoints::G25K51,
    KronrodPoints::G30K61,
];

fn run(f: impl Fn(f64) -> f64, a: f64, b: f64) -> AdaptiveResult<f64> {
    adaptive_gauss_kronrod(f, a, b, &AdaptiveOptions::default())
}

struct Problem {
    name: &'static str,
    f: fn(f64) -> f64,
    b: f64,
    exact: f64,
    /// Number of evaluations of QUADPACK's `dqagse` with the default options,
    /// as compiled from Fortran for SciPy 1.11.4.
    quadpack_evals: usize,
}

/// Integrals on `[0, b]`.
#[rustfmt::skip]
fn problems() -> Vec<Problem> {
    let p = |name, f, b, exact, quadpack_evals| Problem { name, f, b, exact, quadpack_evals };
    vec![
        p("exp(x)", f64::exp, 1.0, 1.0_f64.exp() - 1.0, 21),
        p("sqrt(x)", f64::sqrt, 1.0, 2.0 / 3.0, 231),
        p("ln(x)", f64::ln, 1.0, -1.0, 231),
        p("1/sqrt(x)", |x| 1.0 / x.sqrt(), 1.0, 2.0, 231),
        p("ln(x)/sqrt(x)", |x| x.ln() / x.sqrt(), 1.0, -4.0, 315),
        p("x^-0.9", |x| x.powf(-0.9), 1.0, 10.0, 231),
        p("ln(x)^3", |x| x.ln().powi(3), 1.0, -6.0, 399),
        p("sin(100x)", |x| (100.0 * x).sin(), 1.0, (1.0 - 100.0_f64.cos()) / 100.0, 315),
        // π J₀(50)
        p("cos(50 sin(x))", |x| (50.0 * x.sin()).cos(), PI, 0.175_339_598_585_468_7, 567),
        p("|x - 1/3|", |x| (x - 1.0 / 3.0).abs(), 1.0, 5.0 / 18.0, 189),
        p("1/(1 + 25x^2)", |x| 1.0 / (1.0 + 25.0 * x * x), 1.0, 5.0_f64.atan() / 5.0, 105),
    ]
}

#[test]
fn converges_with_a_valid_error_estimate() {
    for Problem {
        name,
        f,
        b,
        exact,
        quadpack_evals,
    } in problems()
    {
        for rule in RULES {
            let options = AdaptiveOptions {
                rule,
                ..AdaptiveOptions::default()
            };
            let result = adaptive_gauss_kronrod(f, 0.0, b, &options);
            let context = format!("{name}, {rule:?}: {result:?}");
            assert_eq!(result.status, AdaptiveStatus::Converged, "{context}");
            assert!(result.abs_err <= 1e-10 * exact.abs().max(1.0), "{context}");
            assert!((result.value - exact).abs() <= result.abs_err, "{context}");
        }
        assert_eq!(run(f, 0.0, b).n_evals, quadpack_evals, "{name}");
    }
}

/// A narrow peak; the numbers of evaluations are those of QUADPACK.
#[test]
fn larger_tolerances_need_fewer_evaluations() {
    let peak = |x: f64| 1e-3 / ((x - 0.4).powi(2) + 1e-6);
    let exact = 600.0_f64.atan() + 400.0_f64.atan();
    for (tolerance, quadpack_evals) in [(1e-1, 357), (1e-3, 399), (1e-10, 609)] {
        let options = AdaptiveOptions {
            abs_tol: tolerance,
            rel_tol: 0.0,
            ..AdaptiveOptions::default()
        };
        let result = adaptive_gauss_kronrod(peak, 0.0, 1.0, &options);
        assert_eq!(result.status, AdaptiveStatus::Converged);
        assert_eq!(result.n_evals, quadpack_evals);
        assert!((result.value - exact).abs() <= tolerance);
    }
}

#[test]
fn never_evaluates_at_an_end() {
    // Accurate only to the resolution of 1 - x.
    let result = run(
        |x| {
            assert!(0.0 < x && x < 1.0);
            1.0 / (1.0 - x).sqrt()
        },
        0.0,
        1.0,
    );
    assert!((result.value - 2.0).abs() < 1e-6, "{result:?}");

    let result = adaptive_gauss_kronrod(
        |x: f32| {
            assert!(0.0 < x && x < 1.0);
            1.0 / (1.0 - x).sqrt()
        },
        0.0,
        1.0,
        &AdaptiveOptions::default(),
    );
    assert!((result.value - 2.0).abs() < 1e-2, "{result:?}");
}

#[test]
fn statuses() {
    macro_rules! check {
        ($float:ident) => {
            let run = |f: fn($float) -> $float, options: AdaptiveOptions| {
                adaptive_gauss_kronrod(f, 0.0, 1.0, &options)
            };
            let with = |tolerance, max_subdivisions| AdaptiveOptions {
                abs_tol: tolerance,
                rel_tol: tolerance,
                max_subdivisions,
                ..AdaptiveOptions::default()
            };

            let result = run(|x| x.exp(), with(1e-4, 50));
            assert_eq!(result.status, AdaptiveStatus::Converged);
            assert_eq!(result.n_evals, 21);

            // The best estimate is returned with these.
            let result = run(|x| (1000.0 * x).sin(), with(1e-4, 4));
            assert_eq!(result.status, AdaptiveStatus::MaxSubdivisions);
            assert_eq!(result.n_evals, 21 * 7);
            assert!(result.value.is_finite() && result.abs_err > 1e-4);

            let result = run(|x| x.exp(), with(0.0, 50));
            assert_eq!(result.status, AdaptiveStatus::RoundOff);
            assert!((result.value - 1.718_281_8).abs() < 1e-6);

            let result = run(|x| 1.0 / (x * x), with(1e-4, 50));
            assert_eq!(result.status, AdaptiveStatus::Divergent);

            let result = run(|x| (x - 0.5).sin() / (x - 0.5), with(1e-4, 50));
            assert_eq!(result.status, AdaptiveStatus::NonFinite);
            assert!(result.value.is_nan() && result.abs_err.is_nan());
            assert_eq!(result.n_evals, 21);

            for options in [with(-1.0, 50), with(f64::NAN, 50), with(1e-4, 0)] {
                let result = run(|_| panic!("must not be called"), options);
                assert_eq!(result.status, AdaptiveStatus::InvalidInput);
                assert!(result.value.is_nan() && result.abs_err.is_nan());
                assert_eq!(result.n_evals, 0);
            }
        };
    }
    check!(f32);
    check!(f64);
}

/// A singular point that is first met after some subdivisions.
#[test]
fn non_finite_after_subdivisions() {
    let result = run(|x| 1.0 / (x - 0.25), 0.0, 1.0);
    assert_eq!(result.status, AdaptiveStatus::NonFinite);
    assert!(result.value.is_nan() && result.n_evals > 21);
}

#[test]
fn limits() {
    let unreachable = |_| panic!("must not be called");
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (a, b) in [(nan, 1.0), (0.0, nan), (inf, inf), (nan, nan)] {
        let result = run(unreachable, a, b);
        assert_eq!(result.status, AdaptiveStatus::InvalidInput, "[{a}, {b}]");
        assert!(result.value.is_nan());
    }

    let result = run(unreachable, 0.5, 0.5);
    assert_eq!((result.value, result.abs_err), (0.0, 0.0));
    assert_eq!(result.status, AdaptiveStatus::Converged);

    let (forward, backward) = (run(f64::sqrt, 0.0, 2.0), run(f64::sqrt, 2.0, 0.0));
    assert_eq!(backward.value, -forward.value);
    assert_eq!(backward.abs_err, forward.abs_err);
    assert_eq!(backward.status, forward.status);
}

#[test]
fn extreme_intervals() {
    // Neighboring floats: nothing to split.
    let b = 1.0 + f64::EPSILON;
    let result = run(|x| x, 1.0, b);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value / f64::EPSILON - 1.0).abs() < 1e-12);

    // The sum and the difference of the limits overflow.
    let result = run(|_| 1e-300, -1.5e308, 1.5e308);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value / 3e8 - 1.0).abs() < 1e-12);
    let result = run(|_| 1e-300, 1e308, 1.5e308);
    assert!((result.value / 0.5e8 - 1.0).abs() < 1e-12);
}

#[test]
fn stops_when_an_interval_cannot_be_split() {
    // Divergent, with the singularity inside.
    let options = AdaptiveOptions {
        max_subdivisions: 100_000,
        ..AdaptiveOptions::default()
    };
    let result = adaptive_gauss_kronrod(|x: f64| 1.0 / (x - 0.7).abs(), 0.0, 1.0, &options);
    assert_eq!(result.status, AdaptiveStatus::RoundOff);
    assert!(result.n_evals < 10_000, "{result:?}");
}

#[test]
fn f32_result() {
    let options = AdaptiveOptions {
        abs_tol: 1e-5,
        rel_tol: 1e-5,
        ..AdaptiveOptions::default()
    };
    let result = adaptive_gauss_kronrod(f32::ln, 0.0, 1.0, &options);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value + 1.0).abs() < 1e-5);
}

#[test]
fn batch_matches_scalar_exactly() {
    for problem in problems() {
        let mut calls = Vec::new();
        let batch = |xs: &mut [f64]| {
            calls.push(xs.len());
            xs.iter_mut().for_each(|x| *x = (problem.f)(*x));
        };
        let result =
            adaptive_gauss_kronrod_batch(batch, 0.0, problem.b, &AdaptiveOptions::default());
        assert_eq!(result, run(problem.f, 0.0, problem.b), "{}", problem.name);
        assert_eq!(calls.iter().sum::<usize>(), result.n_evals);
        assert!(calls[0] == 21 && calls[1..].iter().all(|n| *n == 42));
    }
    let ln = |xs: &mut [f32]| xs.iter_mut().for_each(|x| *x = x.ln());
    let options = AdaptiveOptions::default();
    assert_eq!(
        adaptive_gauss_kronrod_batch(ln, 0.0, 1.0, &options),
        adaptive_gauss_kronrod(f32::ln, 0.0, 1.0, &options)
    );
}

/// Name, integrand, limits, exact value and number of evaluations of
/// QUADPACK's `dqagie`, which uses the 15-point rule, for the default options.
type InfiniteProblem = (&'static str, fn(f64) -> f64, f64, f64, f64, usize);

fn infinite_problems() -> Vec<InfiniteProblem> {
    const INF: f64 = f64::INFINITY;
    vec![
        ("e^-x^2", |x| (-x * x).exp(), 0.0, INF, PI.sqrt() / 2.0, 195),
        ("1/(1+x^2)", |x| 1.0 / (1.0 + x * x), -INF, INF, PI, 150),
        ("e^x", f64::exp, -INF, 0.0, 1.0, 135),
        ("x^-1.5", |x| x.powf(-1.5), 1.0, INF, 2.0, 165),
        ("x^-2", |x| x.powi(-2), -INF, -2.0, 0.5, 15),
        // Singular at 0 as well.
        (
            "e^-x/sqrt(x)",
            |x| (-x).exp() / x.sqrt(),
            0.0,
            INF,
            PI.sqrt(),
            375,
        ),
        // Not symmetric.
        (
            "e^-(x-5)^2",
            |x| (-(x - 5.0).powi(2)).exp(),
            -INF,
            INF,
            PI.sqrt(),
            750,
        ),
    ]
}

#[test]
fn infinite_intervals() {
    for (name, f, a, b, exact, quadpack_evals) in infinite_problems() {
        for rule in RULES {
            let options = AdaptiveOptions {
                rule,
                ..AdaptiveOptions::default()
            };
            let result = adaptive_gauss_kronrod(f, a, b, &options);
            let context = format!("{name}, {rule:?}: {result:?}");
            assert_eq!(result.status, AdaptiveStatus::Converged, "{context}");
            assert!((result.value - exact).abs() <= result.abs_err, "{context}");
            if rule == KronrodPoints::G7K15 {
                assert_eq!(result.n_evals, quadpack_evals, "{context}");
            }

            let reversed = adaptive_gauss_kronrod(f, b, a, &options);
            assert_eq!(reversed.value, -result.value, "{context}");

            let batch = |xs: &mut [f64]| xs.iter_mut().for_each(|x| *x = f(*x));
            let batch = adaptive_gauss_kronrod_batch(batch, a, b, &options);
            assert_eq!(batch, result, "{context}");
        }
    }
}

#[test]
fn infinite_intervals_in_f32() {
    let options = AdaptiveOptions {
        abs_tol: 1e-4,
        rel_tol: 1e-4,
        ..AdaptiveOptions::default()
    };
    let inf = f32::INFINITY;
    let result = adaptive_gauss_kronrod(|x: f32| (-x * x).exp(), -inf, inf, &options);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value - PI.sqrt() as f32).abs() < 1e-5);
}

#[test]
fn infinite_intervals_edge_cases() {
    let inf = f64::INFINITY;
    let unreachable = |_| panic!("must not be called");
    for (a, b) in [(-inf, -inf), (inf, f64::NAN), (f64::NAN, -inf)] {
        let result = run(unreachable, a, b);
        assert_eq!(result.status, AdaptiveStatus::InvalidInput, "[{a}, {b}]");
    }

    // The integrand is only evaluated inside the interval, at finite points.
    let result = run(
        |x| {
            assert!(x.is_finite() && x > 1.0);
            1.0 / x
        },
        1.0,
        inf,
    );
    assert_ne!(result.status, AdaptiveStatus::Converged);

    // Odd integrands cancel exactly.
    assert_eq!(run(|x| x, -inf, inf).value, 0.0);

    // 1 is lost in 1e20 + 1, so most points round to the limit.
    let options = AdaptiveOptions {
        abs_tol: 0.0,
        ..AdaptiveOptions::default()
    };
    let result = adaptive_gauss_kronrod(|x: f64| x.powi(-2), 1e20, inf, &options);
    assert_eq!(result.status, AdaptiveStatus::RoundOff);
}
