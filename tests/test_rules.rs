use std::f64::consts::PI;

use integrate::{
    batch::CHUNK_SIZE,
    gauss_quadrature::{
        gauss_first_kind_chebyshev_rule, gauss_hermite_rule, gauss_laguerre_rule,
        gauss_second_kind_chebyshev_rule, legendre_rule,
    },
    rules::{GaussChebyshev1, GaussChebyshev2, GaussHermite, GaussLaguerre, GaussLegendre},
    IntegrateError,
};

const ORDERS: [usize; 8] = [1, 2, 3, 20, 99, 100, 101, 500];

/// Runs `check!(Rule, function)` for every rule without limits.
macro_rules! for_each_weighted {
    ($check:ident) => {
        $check!(GaussHermite, gauss_hermite_rule);
        $check!(GaussLaguerre, gauss_laguerre_rule);
        $check!(GaussChebyshev1, gauss_first_kind_chebyshev_rule);
        $check!(GaussChebyshev2, gauss_second_kind_chebyshev_rule);
    };
}

#[test]
fn zero_points_is_an_error() {
    macro_rules! check {
        ($rule:ident, $function:ident) => {
            assert_eq!(
                $rule::<f64>::new(0).unwrap_err(),
                IntegrateError::InvalidOrder
            );
        };
    }
    for_each_weighted!(check);
    assert_eq!(
        GaussLegendre::<f64>::new(0).unwrap_err(),
        IntegrateError::InvalidOrder
    );
}

#[test]
fn rules_match_the_functions_exactly() {
    for n in ORDERS {
        let rule = GaussLegendre::<f64>::new(n).unwrap();
        assert_eq!((rule.nodes().len(), rule.weights().len()), (n, n));
        assert_eq!(
            rule.integrate(f64::cos, -0.3, 1.7),
            legendre_rule(f64::cos, -0.3, 1.7, n)
        );
        let rule = GaussLegendre::<f32>::new(n).unwrap();
        assert_eq!(
            rule.integrate(f32::cos, -0.3, 1.7),
            legendre_rule(f32::cos, -0.3, 1.7, n)
        );
        macro_rules! check {
            ($rule:ident, $function:ident) => {
                let rule = $rule::<f64>::new(n).unwrap();
                assert_eq!((rule.nodes().len(), rule.weights().len()), (n, n));
                assert_eq!(rule.integrate(f64::cos), $function(f64::cos, n));
                let rule = $rule::<f32>::new(n).unwrap();
                assert_eq!(rule.integrate(f32::cos), $function(f32::cos, n));
            };
        }
        for_each_weighted!(check);
    }
}

#[test]
fn batch_matches_scalar_exactly() {
    let cos = |xs: &mut [f64]| xs.iter_mut().for_each(|x| *x = x.cos());
    // One buffer for every rule and size, including more than one chunk.
    let mut scratch = Vec::new();
    for n in [20, CHUNK_SIZE + 7, 3] {
        let rule = GaussLegendre::<f64>::new(n).unwrap();
        for (a, b) in [(0.0, 1.0), (1.0, 0.0)] {
            assert_eq!(
                rule.integrate_batch(cos, a, b, &mut scratch),
                rule.integrate(f64::cos, a, b)
            );
        }
        macro_rules! check {
            ($rule:ident, $function:ident) => {
                let rule = $rule::<f64>::new(n).unwrap();
                assert_eq!(
                    rule.integrate_batch(cos, &mut scratch),
                    rule.integrate(f64::cos)
                );
            };
        }
        for_each_weighted!(check);
    }
}

#[test]
fn batch_reuses_the_buffer() {
    let mut scratch = Vec::with_capacity(20);
    let buffer = scratch.as_ptr();
    let rule = GaussLegendre::<f64>::new(20).unwrap();
    for _ in 0..3 {
        let mut seen = std::ptr::null();
        rule.integrate_batch(|xs| seen = xs.as_ptr(), 0.0, 1.0, &mut scratch);
        assert_eq!(seen, buffer);
        assert_eq!(scratch.as_ptr(), buffer);
    }
}

#[test]
fn invalid_limits_give_nan() {
    let rule = GaussLegendre::<f64>::new(5).unwrap();
    let mut scratch = Vec::new();
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for bad in [inf, -inf, nan] {
        for (a, b) in [(bad, 1.0), (0.0, bad), (bad, bad), (bad, inf)] {
            assert!(rule.integrate(|_| 1.0, a, b).is_nan(), "[{a}, {b}]");
            let batch = rule.integrate_batch(|xs| xs.fill(1.0), a, b, &mut scratch);
            assert!(batch.is_nan(), "[{a}, {b}]");
        }
    }
}

#[test]
fn reversed_and_empty_intervals() {
    let rule = GaussLegendre::<f64>::new(7).unwrap();
    assert_eq!(
        rule.integrate(f64::exp, 2.0, -1.0),
        -rule.integrate(f64::exp, -1.0, 2.0)
    );
    // The integrand is not evaluated on an empty interval.
    assert_eq!(rule.integrate(|_| f64::NAN, 0.5, 0.5), 0.0);
}

#[test]
fn known_integrals() {
    let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-13, "{a} vs {b}");
    let square = |x: f64| x * x;
    close(
        GaussLegendre::new(10).unwrap().integrate(square, 0.0, 3.0),
        9.0,
    );
    close(
        GaussHermite::new(10).unwrap().integrate(square),
        PI.sqrt() / 2.0,
    );
    close(GaussLaguerre::new(10).unwrap().integrate(square), 2.0);
    close(
        GaussChebyshev1::new(10).unwrap().integrate(square),
        PI / 2.0,
    );
    close(
        GaussChebyshev2::new(10).unwrap().integrate(square),
        PI / 8.0,
    );
}
