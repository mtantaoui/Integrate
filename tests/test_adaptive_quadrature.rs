mod problems;

use std::iter::Sum;

use integrate::{adaptive_quadrature::adaptive_simpson_method, IntegrateError};
use num::Float;

use problems::{
    problem01, problem02, problem03, problem04, problem05, problem06, problem07, problem08,
    problem09, problem10, problem11, problem12, problem13, problem14, problem15, problem16,
    problem17, problem18, problem19, problem20, problem21, problem22, problem23, problem24,
    problem25, problem26, problem29, problem30, Problem,
};

pub fn adaptive_simpson_problems<F: Float + Send + Sum + Sync>() -> Vec<Problem<F>> {
    vec![
        problem01(),
        problem02(),
        problem03(),
        problem04(),
        problem05(),
        problem06(),
        problem07(),
        problem08(),
        problem09(),
        problem10(),
        problem11(),
        problem12(),
        problem13(),
        problem14(),
        problem15(),
        problem16(),
        problem17(),
        problem18(),
        problem19(),
        problem20(),
        problem21(),
        problem22(),
        problem23(),
        problem24(),
        problem25(),
        problem26(),
        problem29(),
        problem30(),
    ]
}

fn test_problem_f64(problem: Problem<f64>) {
    let f = problem.function;
    let (a, b) = problem.limits;

    let tolerance = 10.0e-6;
    let min_h = 10.0e-3;

    let result = adaptive_simpson_method(f, a, b, min_h, tolerance);

    match result {
        Ok(res) => {
            let test_passed = problem.check_result(res);
            let test_result = if test_passed { "passed" } else { "failed" };

            println!("{} -- {}", res, problem.exact);

            println!(
                "Method:AdaptiveSimpson -- Problem number:{} -- test:{}",
                problem.id, test_result
            );
            assert!(problem.check_result(res));
        }
        Err(err) => println!(
            "Method:AdaptiveSimpson -- Problem number:{} -- {}",
            problem.id, err
        ),
    };
}

fn test_problem_f32(problem: Problem<f32>) {
    let f = problem.function;
    let (a, b) = problem.limits;

    let tolerance = 10.0e-6;
    let min_h = 10.0e-3;

    let result = adaptive_simpson_method(f, a, b, min_h, tolerance);

    match result {
        Ok(res) => {
            let test_passed = problem.check_result(res);
            let test_result = if test_passed { "passed" } else { "failed" };

            println!("{} -- {}", res, problem.exact);

            println!(
                "Method:AdaptiveSimpson -- Problem number:{} -- test:{}",
                problem.id, test_result
            );
            assert!(problem.check_result(res));
        }
        Err(err) => println!(
            "Method:AdaptiveSimpson -- Problem number:{} -- {}",
            problem.id, err
        ),
    };
}

#[test]
fn test_f32_problems() {
    let problems: Vec<Problem<f32>> = adaptive_simpson_problems();

    for problem in problems.into_iter() {
        test_problem_f32(problem);
    }
}

#[test]
fn test_f64_problems() {
    let problems: Vec<Problem<f64>> = adaptive_simpson_problems();

    for problem in problems.into_iter() {
        test_problem_f64(problem);
    }
}

#[test]
#[should_panic(expected = "min_h must be positive and finite")]
fn test_min_h_zero() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.0, 0.1);
}

#[test]
#[should_panic(expected = "min_h must be positive and finite")]
fn test_min_h_negative_infinite() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, f64::NEG_INFINITY, 0.1);
}

#[test]
#[should_panic(expected = "min_h must be positive and finite")]
fn test_min_h_positive_infinite() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, f64::INFINITY, 0.1);
}

#[test]
#[should_panic(expected = "min_h must be positive and finite")]
fn test_min_h_nan() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, f64::NAN, 0.1);
}

#[test]
#[should_panic(expected = "tolerance must be positive and finite")]
fn test_tolerance_zero() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.1, 0.0);
}

#[test]
#[should_panic(expected = "tolerance must be positive and finite")]
fn test_tolerance_negative_infinite() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.1, f64::NEG_INFINITY);
}

#[test]
#[should_panic(expected = "tolerance must be positive and finite")]
fn test_tolerance_positive_infinite() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.1, f64::INFINITY);
}

#[test]
#[should_panic(expected = "tolerance must be positive and finite")]
fn test_tolerance_nan() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.1, f64::NAN);
}

#[test]
#[should_panic(expected = "min_h must be positive and finite")]
fn test_min_h_negative() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, -1e-3, 0.1);
}

#[test]
#[should_panic(expected = "tolerance must be positive and finite")]
fn test_tolerance_negative() {
    let f = |x: f64| x.exp();
    let _ = adaptive_simpson_method(f, 0.0, 1.0, 0.1, -1e-6);
}

#[test]
fn test_closure_owning_captured_data() {
    // Neither `Copy` (owns a `Vec`) nor `Sync` (holds a `Cell`).
    let coefficients: Vec<f64> = (1..=3).map(f64::from).collect();
    let calls = std::cell::Cell::new(0_usize);
    let f = move |x: f64| {
        calls.set(calls.get() + 1);
        coefficients.iter().rev().fold(0.0, |acc, c| acc * x + c)
    };

    // 1 + 2x + 3x² integrates to 3 on [0, 1].
    let result = adaptive_simpson_method(f, 0.0, 1.0, 1e-3, 1e-9).unwrap();
    assert!((result - 3.0).abs() < 1e-12);
}

#[test]
fn test_tolerance_not_reached() {
    let f = |x: f64| 1.0 / x.sqrt();
    let result = adaptive_simpson_method(f, 0.0, 1.0, 1e-3, 1e-9);
    assert_eq!(result, Err(IntegrateError::ToleranceNotReached));
}

/// Runs the method on `f`, and panics instead of running forever.
fn bounded(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    min_h: f64,
    tolerance: f64,
) -> Result<f64, IntegrateError> {
    let calls = std::cell::Cell::new(0_usize);
    let counted = |x| {
        calls.set(calls.get() + 1);
        assert!(calls.get() < 20_000, "does not terminate");
        f(x)
    };
    adaptive_simpson_method(counted, a, b, min_h, tolerance)
}

#[test]
fn test_terminates_at_the_resolution_of_floats() {
    let not_reached = Err(IntegrateError::ToleranceNotReached);
    // NaN at 0.5 only. The last subinterval ends there, and its midpoint rounds
    // to its upper limit.
    let sinc = |x: f64| (x - 0.5).sin() / (x - 0.5);
    assert_eq!(bounded(sinc, 0.0, 1.0, 1e-300, 1e-6), not_reached);
    // The midpoint rounds to the lower limit.
    assert_eq!(bounded(|x| 1.0 / x, 0.0, 1.0, 1e-300, 1e-6), not_reached);
    assert_eq!(bounded(|_| f64::NAN, 0.0, 1.0, 1e-300, 1e-6), not_reached);
    // The midpoint overflows.
    assert_eq!(
        bounded(|x| 1.0 / x, 1e308, 1.5e308, 1e-3, 1e-6),
        not_reached
    );
}

#[test]
fn test_non_finite_limits() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (a, b) in [
        (0.0, inf),
        (-inf, 0.0),
        (-inf, inf),
        (inf, 0.0),
        (inf, inf),
        (nan, 1.0),
        (0.0, nan),
    ] {
        let result = bounded(|_| panic!("must not be called"), a, b, 1e-3, 1e-6);
        assert_eq!(result, Err(IntegrateError::InvalidLimits), "[{a}, {b}]");
    }
}

#[test]
fn test_equal_and_reversed_limits() {
    let unreachable = |_| panic!("must not be called");
    assert_eq!(bounded(unreachable, 1.0, 1.0, 1e-3, 1e-6), Ok(0.0));

    let forward = bounded(f64::exp, 0.0, 1.0, 1e-3, 1e-6).unwrap();
    assert!((forward - (1.0_f64.exp() - 1.0)).abs() < 1e-6);
    assert_eq!(bounded(f64::exp, 1.0, 0.0, 1e-3, 1e-6), Ok(-forward));

    // Errors are passed on.
    assert_eq!(
        bounded(|x| 1.0 / x, 1.0, 0.0, 1e-3, 1e-6),
        Err(IntegrateError::ToleranceNotReached)
    );
}
