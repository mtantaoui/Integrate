use codspeed_criterion_compat::{
    black_box, criterion_group, criterion_main, BenchmarkId, Criterion,
};
use integrate::adaptive_quadrature::{
    adaptive_gauss_kronrod, adaptive_simpson_method, AdaptiveOptions, TanhSinh,
};
use integrate::romberg::romberg_method;
use integrate::rules::GaussLegendre;

// Compare adaptive Simpson and Romberg on a smooth integrand, sweeping
// over accuracy targets (adaptive) and extrapolation depth (Romberg).
fn bench_smooth(c: &mut Criterion) {
    let f = |x: f64| x.exp();
    let a = 0.0_f64;
    let b = 1.0_f64;
    let min_h = 1e-10_f64;

    let mut group = c.benchmark_group("adaptive/smooth");

    for tol_exp in [4_i32, 6, 8, 10] {
        let tol = 10.0_f64.powi(-tol_exp);
        group.bench_with_input(
            BenchmarkId::new("adaptive_simpson", format!("1e-{tol_exp}")),
            &tol,
            |bench, &tol| {
                bench.iter(|| {
                    adaptive_simpson_method(black_box(f), black_box(a), black_box(b), min_h, tol)
                        .unwrap()
                });
            },
        );
    }

    // n_columns controls Richardson extrapolation depth; total evaluations ≈ 2^(n-1)+1.
    for n_cols in [4_usize, 6, 8, 10, 12] {
        group.bench_with_input(BenchmarkId::new("romberg", n_cols), &n_cols, |bench, &n| {
            bench.iter(|| {
                romberg_method::<_, f64, usize>(black_box(f), black_box(a), black_box(b), n)
            });
        });
    }

    group.finish();
}

// Same comparison on a mildly oscillatory integrand.
fn bench_oscillatory(c: &mut Criterion) {
    use std::f64::consts::PI;
    let f = |x: f64| (10.0 * PI * x).sin();
    let a = 0.0_f64;
    let b = 1.0_f64;
    let min_h = 1e-10_f64;

    let mut group = c.benchmark_group("adaptive/oscillatory");

    for tol_exp in [4_i32, 6, 8] {
        let tol = 10.0_f64.powi(-tol_exp);
        group.bench_with_input(
            BenchmarkId::new("adaptive_simpson", format!("1e-{tol_exp}")),
            &tol,
            |bench, &tol| {
                bench.iter(|| {
                    adaptive_simpson_method(black_box(f), black_box(a), black_box(b), min_h, tol)
                        .unwrap()
                });
            },
        );
    }

    for n_cols in [4_usize, 6, 8, 10, 12] {
        group.bench_with_input(BenchmarkId::new("romberg", n_cols), &n_cols, |bench, &n| {
            bench.iter(|| {
                romberg_method::<_, f64, usize>(black_box(f), black_box(a), black_box(b), n)
            });
        });
    }

    group.finish();
}

// Adaptive Gauss-Kronrod with its default tolerance. The fixed rule shows the
// cost of the same number of evaluations without subdivision.
fn bench_gauss_kronrod(c: &mut Criterion) {
    let mut group = c.benchmark_group("adaptive/gauss_kronrod");
    type Integrand = fn(f64) -> f64;
    let integrands: [(&str, Integrand); 3] = [
        ("smooth", |x| 1.0 / (1.0 + x * x)),
        ("singular", |x| 1.0 / x.sqrt()),
        ("oscillatory", |x| (100.0 * x).sin()),
    ];
    let options = AdaptiveOptions::default();
    for (name, f) in integrands {
        group.bench_function(BenchmarkId::new("adaptive", name), |bench| {
            bench.iter(|| adaptive_gauss_kronrod(f, black_box(0.0), black_box(1.0), &options));
        });
        let n = adaptive_gauss_kronrod(f, 0.0, 1.0, &options).n_evals;
        let rule = GaussLegendre::<f64>::new(n).unwrap();
        group.bench_function(BenchmarkId::new("legendre", name), |bench| {
            bench.iter(|| rule.integrate(f, black_box(0.0), black_box(1.0)));
        });
    }
    group.finish();
}

// Building the rule, and using it on an integrand that is singular at 0.
fn bench_tanh_sinh(c: &mut Criterion) {
    let mut group = c.benchmark_group("adaptive/tanh_sinh");
    group.bench_function("new", |bench| {
        bench.iter(|| TanhSinh::<f64>::new(black_box(6)).unwrap());
    });
    let rule = TanhSinh::<f64>::new(10).unwrap();
    group.bench_function("singular", |bench| {
        bench.iter(|| rule.integrate(|x| 1.0 / x.sqrt(), black_box(0.0), black_box(1.0), 1e-10));
    });
    group.finish();
}

criterion_group!(
    benches,
    bench_smooth,
    bench_oscillatory,
    bench_gauss_kronrod,
    bench_tanh_sinh
);
criterion_main!(benches);
