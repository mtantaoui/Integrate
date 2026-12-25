use codspeed_criterion_compat::{
    black_box, criterion_group, criterion_main, BenchmarkId, Criterion,
};
use integrate::gauss_kronrod::{gauss_kronrod_rule, KronrodPoints};
use integrate::gauss_quadrature::{
    gauss_first_kind_chebyshev_rule, gauss_hermite_rule, gauss_laguerre_rule,
    gauss_second_kind_chebyshev_rule, legendre_rule,
};
use integrate::rules::{GaussHermite, GaussLegendre};

// Compare Gauss-Legendre and Gauss-Kronrod on a smooth finite-interval integrand.
fn bench_finite_interval(c: &mut Criterion) {
    let f = |x: f64| x.exp();
    let a = 0.0_f64;
    let b = 1.0_f64;

    let mut group = c.benchmark_group("gauss/finite_interval");

    for n in [10_usize, 50, 100, 500] {
        group.bench_with_input(BenchmarkId::new("legendre", n), &n, |bench, &n| {
            bench.iter(|| legendre_rule(black_box(f), black_box(a), black_box(b), n));
        });
    }

    // Named after the size of the embedded Gauss rule.
    for (n, points) in [
        (7, KronrodPoints::G7K15),
        (10, KronrodPoints::G10K21),
        (15, KronrodPoints::G15K31),
        (20, KronrodPoints::G20K41),
    ] {
        group.bench_with_input(BenchmarkId::new("kronrod", n), &points, |bench, &points| {
            bench.iter(|| gauss_kronrod_rule(black_box(f), black_box(a), black_box(b), points));
        });
    }

    group.finish();
}

// Compare first- and second-kind Chebyshev rules.
// The integrand is the unweighted part f(x); the weight is built into the rule.
fn bench_chebyshev(c: &mut Criterion) {
    let f = |x: f64| x.cos();

    let mut group = c.benchmark_group("gauss/chebyshev");

    for n in [10_usize, 50, 100, 500] {
        group.bench_with_input(BenchmarkId::new("first_kind", n), &n, |bench, &n| {
            bench.iter(|| gauss_first_kind_chebyshev_rule(black_box(f), n));
        });
        group.bench_with_input(BenchmarkId::new("second_kind", n), &n, |bench, &n| {
            bench.iter(|| gauss_second_kind_chebyshev_rule(black_box(f), n));
        });
    }

    group.finish();
}

// Reusing a rule object against recomputing the nodes on every call.
fn bench_reuse(c: &mut Criterion) {
    let f = |x: f64| 1.0 / (1.0 + x * x);
    let n = 20;

    let mut group = c.benchmark_group("gauss/reuse");

    let hermite = GaussHermite::<f64>::new(n).unwrap();
    group.bench_function("hermite/function", |bench| {
        bench.iter(|| gauss_hermite_rule(black_box(f), black_box(n)));
    });
    group.bench_function("hermite/rule", |bench| {
        bench.iter(|| black_box(&hermite).integrate(black_box(f)));
    });

    let legendre = GaussLegendre::<f64>::new(n).unwrap();
    let (a, b) = (0.0, 1.0);
    group.bench_function("legendre/function", |bench| {
        bench.iter(|| legendre_rule(black_box(f), black_box(a), black_box(b), black_box(n)));
    });
    group.bench_function("legendre/rule", |bench| {
        bench.iter(|| black_box(&legendre).integrate(black_box(f), black_box(a), black_box(b)));
    });

    group.finish();
}

// Four tracking-error costs (IAE, ISE, ITAE, ITSE) of the same signal: one
// `integrate_vec` call against four separate integrals.
fn bench_vec(c: &mut Criterion) {
    let error = |t: f64| (-0.8 * t).exp() * (3.0 * t).cos();
    let rule = GaussLegendre::<f64>::new(50).unwrap();
    let (a, b) = (0.0, 5.0);

    let mut group = c.benchmark_group("gauss/four_costs");

    group.bench_function("separate", |bench| {
        bench.iter(|| {
            let (a, b) = (black_box(a), black_box(b));
            [
                rule.integrate(|t| error(t).abs(), a, b),
                rule.integrate(|t| error(t).powi(2), a, b),
                rule.integrate(|t| t * error(t).abs(), a, b),
                rule.integrate(|t| t * error(t).powi(2), a, b),
            ]
        });
    });
    let (mut scratch, mut out) = (Vec::new(), [0.0; 4]);
    group.bench_function("integrate_vec", |bench| {
        bench.iter(|| {
            rule.integrate_vec(
                |ts, values| {
                    for (t, row) in ts.iter().zip(values.as_chunks_mut().0) {
                        let e = error(*t);
                        *row = [e.abs(), e * e, t * e.abs(), t * e * e];
                    }
                },
                black_box(a),
                black_box(b),
                &mut scratch,
                &mut out,
            );
            out
        });
    });

    group.finish();
}

// Rules on infinite domains; node/weight computation dominates the cost.
fn bench_infinite_interval(c: &mut Criterion) {
    let f = |x: f64| x.cos();

    let mut group = c.benchmark_group("gauss/infinite_interval");

    for n in [10_usize, 50, 100] {
        group.bench_with_input(BenchmarkId::new("laguerre", n), &n, |bench, &n| {
            bench.iter(|| gauss_laguerre_rule(black_box(f), n));
        });
        group.bench_with_input(BenchmarkId::new("hermite", n), &n, |bench, &n| {
            bench.iter(|| gauss_hermite_rule(black_box(f), n));
        });
    }

    group.finish();
}

criterion_group!(
    benches,
    bench_finite_interval,
    bench_chebyshev,
    bench_infinite_interval,
    bench_reuse,
    bench_vec
);
criterion_main!(benches);
