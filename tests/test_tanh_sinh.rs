use integrate::{
    adaptive_quadrature::{AdaptiveResult, AdaptiveStatus, TanhSinh},
    IntegrateError,
};

fn rule() -> TanhSinh<f64> {
    TanhSinh::new(10).unwrap()
}

#[track_caller]
fn assert_converged(result: AdaptiveResult<f64>, exact: f64, tolerance: f64) {
    assert_eq!(result.status, AdaptiveStatus::Converged, "{result:?}");
    let error = (result.value - exact).abs();
    assert!(error <= tolerance * exact.abs(), "{exact}: {result:?}");
    assert!(error <= result.abs_err, "{exact}: {result:?}");
}

#[test]
fn max_level_is_checked() {
    for level in [0, 13, usize::MAX] {
        let error = TanhSinh::<f64>::new(level).unwrap_err();
        assert_eq!(error, IntegrateError::InvalidOrder);
    }
    for level in 1..=12 {
        assert!(TanhSinh::<f64>::new(level).is_ok());
        assert!(TanhSinh::<f32>::new(level).is_ok());
    }
}

#[test]
fn singular_at_zero() {
    let rule = rule();
    let check = |f: fn(f64) -> f64, exact| {
        assert_converged(rule.integrate(f, 0.0, 1.0, 1e-12), exact, 1e-14);
    };
    check(f64::exp, 1.0_f64.exp() - 1.0);
    check(f64::sqrt, 2.0 / 3.0);
    check(f64::ln, -1.0);
    check(|x| x.ln() / x.sqrt(), -4.0);
    check(|x| x.powf(-0.9), 10.0);
}

#[test]
fn distances_are_accurate_at_both_limits() {
    let rule = rule();
    for (a, b) in [(0.0_f64, 1.0_f64), (1.0, 3.0), (-1e3, 7.0)] {
        let exact = 2.0 * (b - a).sqrt();
        let upper = |_, _, to_b: f64| 1.0 / to_b.sqrt();
        let lower = |_, from_a: f64, _| 1.0 / from_a.sqrt();
        assert_converged(
            rule.integrate_with_distances(upper, a, b, 1e-13),
            exact,
            1e-15,
        );
        assert_converged(
            rule.integrate_with_distances(lower, a, b, 1e-13),
            exact,
            1e-15,
        );
        // Singular at both limits: ∫ 1/√((x-a)(b-x)) dx = π
        let both = |_, d: f64, e: f64| 1.0 / (d.sqrt() * e.sqrt());
        let result = rule.integrate_with_distances(both, a, b, 1e-13);
        assert_converged(result, std::f64::consts::PI, 1e-14);
    }
}

#[test]
fn distances_match_the_point() {
    let (a, b) = (1.0, 3.0);
    let check = |x: f64, from_a: f64, to_b: f64| {
        assert!(from_a > 0.0 && to_b > 0.0);
        assert!((x - a).abs() - from_a <= 1e-15 && (b - x).abs() - to_b <= 1e-15);
        assert!((from_a + to_b - 2.0).abs() <= 1e-15);
        x
    };
    let forward = rule().integrate_with_distances(check, a, b, 1e-12);
    assert_converged(forward, 4.0, 1e-14);

    // Reversed: the distances are still to the first and to the second limit.
    let backward =
        rule().integrate_with_distances(|x, to_b, to_a| check(x, to_a, to_b), b, a, 1e-12);
    assert_eq!(backward.value, -forward.value);
    assert_eq!(backward.abs_err, forward.abs_err);
}

#[test]
fn the_loss_next_to_a_limit_is_in_the_error_estimate() {
    let f = |x: f64| {
        assert!(0.0 < x && x < 1.0);
        1.0 / (1.0 - x).sqrt()
    };
    let result = rule().integrate(f, 0.0, 1.0, 1e-12);
    assert_eq!(result.status, AdaptiveStatus::RoundOff);
    let error = (result.value - 2.0).abs();
    assert!(
        error <= result.abs_err && result.abs_err < 1e-6,
        "{result:?}"
    );

    let result = rule().integrate(f, 0.0, 1.0, 1e-5);
    assert_eq!(result.status, AdaptiveStatus::Converged);
}

#[test]
fn statuses() {
    let rule = TanhSinh::<f64>::new(6).unwrap();
    let status = |f: fn(f64) -> f64, a, b, tol| rule.integrate(f, a, b, tol).status;

    // Too few levels for a jump inside the interval.
    let jump = |x: f64| if x < 0.3 { 1.0 } else { 0.0 };
    assert_eq!(
        status(jump, 0.0, 1.0, 1e-8),
        AdaptiveStatus::MaxSubdivisions
    );

    assert_eq!(status(f64::exp, 0.0, 1.0, 0.0), AdaptiveStatus::RoundOff);
    let odd = rule.integrate(|x| x.powi(3), -1.0, 1.0, 1e-8);
    assert_eq!((odd.value, odd.status), (0.0, AdaptiveStatus::RoundOff));

    assert_eq!(
        status(|x| 1.0 / x, 0.0, 1.0, 1e-8),
        AdaptiveStatus::Divergent
    );
    let at_one = |x: f64| 1.0 / (1.0 - x);
    assert_eq!(status(at_one, 0.0, 1.0, 1e-8), AdaptiveStatus::Divergent);

    let result = rule.integrate(|x| x.sin() / x, -1.0, 1.0, 1e-8);
    assert_eq!(result.status, AdaptiveStatus::NonFinite);
    assert!(result.value.is_nan() && result.abs_err.is_nan());
}

#[test]
fn limits_and_tolerance() {
    let rule = rule();
    let unreachable = |_| panic!("must not be called");
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (a, b, tol) in [
        (0.0, inf, 1e-8),
        (-inf, 0.0, 1e-8),
        (nan, 1.0, 1e-8),
        (0.0, nan, 1e-8),
        (0.0, 1.0, nan),
        (0.0, 1.0, -1.0),
    ] {
        let result = rule.integrate(unreachable, a, b, tol);
        assert_eq!(result.status, AdaptiveStatus::InvalidInput);
        assert!(result.value.is_nan());
        assert_eq!(result.n_evals, 0);
    }

    let result = rule.integrate(unreachable, 0.5, 0.5, 1e-8);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert_eq!((result.value, result.n_evals), (0.0, 0));

    let forward = rule.integrate(f64::ln, 0.0, 2.0, 1e-10);
    let backward = rule.integrate(f64::ln, 2.0, 0.0, 1e-10);
    assert_eq!(backward.value, -forward.value);
}

#[test]
fn extreme_intervals() {
    // The width overflows.
    let result = rule().integrate(|_| 1e-300, -1.5e308, 1.5e308, 1e-12);
    assert_converged(result, 3e8, 1e-14);

    // No point to evaluate but the center: not reported as accurate.
    let result = rule().integrate(|_| 1.0, 1.0, 1.0 + f64::EPSILON, 1e-8);
    assert_eq!(result.status, AdaptiveStatus::RoundOff);
    assert!((result.value - f64::EPSILON).abs() <= result.abs_err);
}

#[test]
fn f32_results() {
    let rule = TanhSinh::<f32>::new(8).unwrap();
    let result = rule.integrate(|x| x.ln() / x.sqrt(), 0.0, 1.0, 1e-5);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value + 4.0).abs() < 1e-5);

    let result = rule.integrate_with_distances(|_, _, to_b| 1.0 / to_b.sqrt(), 1.0, 3.0, 1e-5);
    assert_eq!(result.status, AdaptiveStatus::Converged);
    assert!((result.value - 8.0_f32.sqrt()).abs() < 1e-5);
}

#[test]
fn counts_evaluations() {
    let calls = std::cell::Cell::new(0);
    let f = |x: f64| {
        calls.set(calls.get() + 1);
        x.sqrt()
    };
    assert_eq!(rule().integrate(f, 0.0, 1.0, 1e-10).n_evals, calls.get());
}
