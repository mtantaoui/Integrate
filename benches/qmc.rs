use codspeed_criterion_compat::{
    black_box, criterion_group, criterion_main, BenchmarkId, Criterion,
};
use integrate::qmc::{Halton, Sobol};

// 1024 points, as generated for a population or an integral.
fn bench_fill(c: &mut Criterion) {
    const POINTS: usize = 1024;
    let mut group = c.benchmark_group("qmc/fill_1024");

    for dim in [2_usize, 10, 100] {
        let mut out = vec![0.0; POINTS * dim];
        let sobol = Sobol::new(dim).unwrap();
        group.bench_function(BenchmarkId::new("sobol", dim), |bench| {
            bench.iter(|| sobol.clone().fill(black_box(&mut out)));
        });
        let scrambled = Sobol::scrambled(dim, 1).unwrap();
        group.bench_function(BenchmarkId::new("sobol_scrambled", dim), |bench| {
            bench.iter(|| scrambled.clone().fill(black_box(&mut out)));
        });
    }
    let mut out = vec![0.0; POINTS * 10];
    let halton = Halton::shifted(10, 1).unwrap();
    group.bench_function(BenchmarkId::new("halton_shifted", 10), |bench| {
        bench.iter(|| halton.clone().fill(black_box(&mut out)));
    });

    group.finish();
}

fn bench_new(c: &mut Criterion) {
    let mut group = c.benchmark_group("qmc/new");
    for dim in [10_usize, 1024] {
        group.bench_with_input(BenchmarkId::new("sobol", dim), &dim, |bench, &dim| {
            bench.iter(|| Sobol::scrambled(black_box(dim), 1));
        });
    }
    group.finish();
}

criterion_group!(benches, bench_fill, bench_new);
criterion_main!(benches);
