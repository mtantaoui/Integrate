use integrate::sampled::{cumulative_trapezoid, simpson, trapezoid, trapezoid_xy};

const X: [f64; 8] = [0.0, 0.1, 0.35, 0.4, 0.9, 1.0, 1.7, 2.0];
const Y: [f64; 8] = [0.3, -1.2, 2.5, 4.1, 0.7, -0.6, 1.9, 3.2];
const DX: f64 = 0.25;

/// SciPy 1.18.1 on the first `n` samples: `(n, trapezoid(y, dx=DX),
/// trapezoid(y, x), simpson(y, dx=DX))`.
const SCIPY: [(usize, f64, f64, f64); 7] = [
    (2, -0.1125, -0.045, -0.1125),
    (3, 0.05, 0.1175, -0.166_666_666_666_666_66),
    (4, 0.875, 0.2825, 0.702_083_333_333_333_4),
    (5, 1.475, 1.4825, 1.466_666_666_666_666_3),
    (6, 1.4875, 1.4875, 1.435_416_666_666_666_3),
    (7, 1.65, 1.9425, 1.483_333_333_333_333),
    (8, 2.2875, 2.7075, 2.145_833_333_333_333),
];

/// SciPy 1.18.1: `cumulative_trapezoid(Y, dx=DX, initial=0)`.
const SCIPY_CUMULATIVE: [f64; 8] = [0.0, -0.1125, 0.05, 0.875, 1.475, 1.4875, 1.65, 2.2875];

fn assert_close(value: f64, expected: f64, tol: f64, context: &str) {
    assert!(
        (value - expected).abs() <= tol,
        "{context}: {value} vs {expected}"
    );
}

/// `n` samples of `f` on `[a, b]` and their spacing.
fn sample(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> (Vec<f64>, f64) {
    let dx = (b - a) / (n - 1) as f64;
    ((0..n).map(|i| f(a + i as f64 * dx)).collect(), dx)
}

#[test]
fn agrees_with_scipy() {
    for (n, trap, trap_xy, simp) in SCIPY {
        let y = &Y[..n];
        assert_close(trapezoid(y, DX), trap, 1e-15, "trapezoid");
        assert_close(trapezoid_xy(&X[..n], y), trap_xy, 1e-15, "trapezoid_xy");
        assert_close(simpson(y, DX), simp, 1e-15, "simpson");
    }
    let mut out = [f64::NAN; 8];
    cumulative_trapezoid(&Y, DX, &mut out);
    for (value, expected) in out.into_iter().zip(SCIPY_CUMULATIVE) {
        assert_close(value, expected, 1e-15, "cumulative_trapezoid");
    }
}

#[test]
fn trapezoid_is_exact_for_lines() {
    let line = |x: f64| 3.0 * x - 1.0;
    // Integral of the line on [0, x].
    let exact = |x: f64| 1.5 * x * x - x;
    for n in 2..=9 {
        let (y, dx) = sample(line, 0.0, 2.0, n);
        assert_close(trapezoid(&y, dx), exact(2.0), 1e-14, "trapezoid");
        let mut out = vec![f64::NAN; n];
        cumulative_trapezoid(&y, dx, &mut out);
        for (i, value) in out.into_iter().enumerate() {
            assert_close(value, exact(i as f64 * dx), 1e-14, "cumulative");
        }
    }
    let y = X.map(line);
    assert_close(trapezoid_xy(&X, &y), exact(2.0), 1e-14, "trapezoid_xy");
}

#[test]
fn simpson_is_exact_for_cubics_and_quadratics() {
    for n in 3..=12 {
        // Odd number of samples: cubics. Even: quadratics.
        let cubic = if n % 2 == 1 { 1.0 } else { 0.0 };
        let (y, dx) = sample(|x| cubic * x.powi(3) - 2.0 * x * x + x - 4.0, -1.0, 2.0, n);
        let exact = cubic * 3.75 - 6.0 + 1.5 - 12.0;
        assert_close(simpson(&y, dx), exact, 1e-13, &format!("n={n}"));
    }
}

/// Error ratio when the spacing is halved, for $\int_0^1 e^x\,dx$.
fn error_ratio(rule: fn(&[f64], f64) -> f64, n: usize) -> f64 {
    let error = |intervals: usize| {
        let (y, dx) = sample(f64::exp, 0.0, 1.0, intervals + 1);
        (rule(&y, dx) - (1.0_f64.exp() - 1.0)).abs()
    };
    error(n) / error(2 * n)
}

#[test]
fn convergence_order() {
    let ratio = error_ratio(trapezoid, 32);
    assert!((ratio - 4.0).abs() < 0.01, "trapezoid: {ratio}");
    let ratio = error_ratio(simpson, 32);
    assert!((ratio - 16.0).abs() < 0.1, "simpson: {ratio}");
}

/// The correction of the last interval keeps the fourth order for an odd number
/// of intervals.
#[test]
fn simpson_order_with_an_even_number_of_samples() {
    let error = |intervals: usize| {
        let (y, dx) = sample(f64::exp, 0.0, 1.0, intervals + 1);
        (simpson(&y, dx) - (1.0_f64.exp() - 1.0)).abs()
    };
    let order = (error(33) / error(99)).ln() / 3.0_f64.ln();
    assert!((order - 4.0).abs() < 0.1, "order {order}");
}

#[test]
fn fewer_than_two_samples_give_zero() {
    for y in [&[][..], &[5.0]] {
        assert_eq!(trapezoid(y, 0.1), 0.0);
        assert_eq!(trapezoid_xy(y, y), 0.0);
        assert_eq!(simpson(y, 0.1), 0.0);
        let mut out = vec![f64::NAN; y.len()];
        cumulative_trapezoid(y, 0.1, &mut out);
        assert!(out.iter().all(|v| *v == 0.0));
    }
}

#[test]
fn f32_samples_accumulate_in_f64() {
    // Summed in f32, a million times 0.1 is off by almost 1%.
    let y = vec![0.1_f32; 1_000_001];
    let expected = 100_000.0_f32;
    assert_eq!(trapezoid(&y, 1.0), expected);
    assert_eq!(simpson(&y, 1.0), expected);
    let mut out = vec![0.0; y.len()];
    cumulative_trapezoid(&y, 1.0, &mut out);
    assert_eq!(out[1_000_000], expected);
}

#[test]
#[should_panic(expected = "x and y must have the same length")]
fn trapezoid_xy_length_mismatch_panics() {
    trapezoid_xy(&[0.0, 1.0], &[1.0]);
}

#[test]
#[should_panic(expected = "y and out must have the same length")]
fn cumulative_length_mismatch_panics() {
    cumulative_trapezoid(&[0.0, 1.0], 1.0, &mut [0.0]);
}
