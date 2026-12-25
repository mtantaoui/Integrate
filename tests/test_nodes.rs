use std::f64::consts::PI;

use integrate::nodes::{
    gauss_chebyshev1, gauss_chebyshev2, gauss_hermite, gauss_laguerre, gauss_legendre,
};

type Generator = fn(usize) -> (Vec<f64>, Vec<f64>);

const ALL: [(&str, Generator); 5] = [
    ("legendre", gauss_legendre),
    ("hermite", gauss_hermite),
    ("laguerre", gauss_laguerre),
    ("chebyshev1", gauss_chebyshev1),
    ("chebyshev2", gauss_chebyshev2),
];

/// Checks $\sum_i w_i x_i^k$ against `moment(k)` for every `k <= max_degree`.
/// The error is measured against $\sum_i w_i |x_i|^k$, since odd moments
/// cancel to 0 on symmetric rules.
fn check_moments(
    name: &str,
    rule: Generator,
    n: usize,
    max_degree: usize,
    tol: f64,
    moment: impl Fn(usize) -> f64,
) {
    let (x, w) = rule(n);
    for k in 0..=max_degree {
        let terms = || x.iter().zip(&w).map(|(x, w)| w * x.powi(k as i32));
        let sum: f64 = terms().sum();
        let scale: f64 = terms().map(f64::abs).sum();
        let error = (sum - moment(k)).abs();
        assert!(
            error <= tol * scale,
            "{name} n={n} k={k}: {sum} vs {}",
            moment(k)
        );
    }
}

/// Zero for odd `k`, `even(k)` otherwise.
fn symmetric(even: impl Fn(usize) -> f64) -> impl Fn(usize) -> f64 {
    move |k| if k % 2 == 1 { 0.0 } else { even(k) }
}

/// $\int_{-1}^1 x^k / \sqrt{1-x^2}\,dx = \pi (k-1)!!/k!!$ for even `k`.
fn chebyshev1_moment(k: usize) -> f64 {
    (1..=k / 2).fold(PI, |m, j| m * (2 * j - 1) as f64 / (2 * j) as f64)
}

#[test]
fn exact_up_to_degree_2n_minus_1() {
    for n in 1..=64 {
        let d = 2 * n - 1;
        check_moments(
            "legendre",
            gauss_legendre,
            n,
            d,
            1e-13,
            symmetric(|k| 2.0 / (k + 1) as f64),
        );
        // Γ((k+1)/2)
        check_moments(
            "hermite",
            gauss_hermite,
            n,
            d,
            1e-12,
            symmetric(|k| (1..=k / 2).fold(PI.sqrt(), |m, j| m * (j as f64 - 0.5))),
        );
        // k!
        check_moments("laguerre", gauss_laguerre, n, d, 1e-12, |k| {
            (1..=k).fold(1.0, |m, j| m * j as f64)
        });
        check_moments(
            "chebyshev1",
            gauss_chebyshev1,
            n,
            d,
            1e-13,
            symmetric(chebyshev1_moment),
        );
        check_moments(
            "chebyshev2",
            gauss_chebyshev2,
            n,
            d,
            1e-13,
            symmetric(|k| chebyshev1_moment(k) / (k + 2) as f64),
        );
    }
}

/// Above 100 points, the Legendre nodes come from an asymptotic formula
/// instead of tables.
#[test]
fn legendre_beyond_the_tables() {
    for n in [99, 100, 101, 102, 1000, 1001] {
        check_moments(
            "legendre",
            gauss_legendre,
            n,
            2 * n - 1,
            1e-12,
            symmetric(|k| 2.0 / (k + 1) as f64),
        );
    }
}

#[test]
fn ascending_with_matching_lengths() {
    for (name, rule) in ALL {
        for n in [1, 2, 3, 4, 5, 20, 99, 100, 101, 102, 501] {
            let (x, w) = rule(n);
            assert_eq!((x.len(), w.len()), (n, n), "{name} n={n}");
            assert!(x.windows(2).all(|p| p[0] < p[1]), "{name} n={n}");
        }
    }
}

#[test]
fn symmetric_rules_are_exactly_symmetric() {
    for (name, rule) in ALL.into_iter().filter(|(name, _)| *name != "laguerre") {
        for n in [1, 2, 3, 4, 5, 20, 99, 100, 101, 102, 501] {
            let (x, w) = rule(n);
            for i in 0..n {
                assert_eq!(x[i], -x[n - 1 - i], "{name} n={n} i={i}");
                assert_eq!(w[i], w[n - 1 - i], "{name} n={n} i={i}");
            }
        }
    }
}

#[test]
fn zero_points_gives_empty_vectors() {
    for (name, rule) in ALL {
        assert_eq!(rule(0), (vec![], vec![]), "{name}");
    }
}
