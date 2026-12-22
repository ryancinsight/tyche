//! Distribution-function cost instrument.
//!
//! Times each family's density, distribution function, survival function
//! and quantile at a central point and in a deep tail, so the price of the
//! double-word arguments and first-order corrections is visible beside the
//! special functions they call.

use core::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use tyche_core::{
    Beta, Binomial, ChiSquared, ContinuousDistribution, DiscreteDistribution, Exponential, FisherF,
    Gamma, Normal, Poisson, StudentT,
};

fn continuous(
    criterion: &mut Criterion,
    name: &str,
    distribution: &dyn ContinuousDistribution<f64>,
    central: f64,
    tail: f64,
) {
    let mut group = criterion.benchmark_group(name);
    for (label, x) in [("central", central), ("tail", tail)] {
        group.bench_function(format!("pdf/{label}"), |b| {
            b.iter(|| distribution.pdf(black_box(x)));
        });
        group.bench_function(format!("cdf/{label}"), |b| {
            b.iter(|| distribution.cdf(black_box(x)));
        });
        group.bench_function(format!("sf/{label}"), |b| {
            b.iter(|| distribution.sf(black_box(x)));
        });
    }
    for (label, p) in [("central", 0.3), ("tail", 1e-30)] {
        group.bench_function(format!("quantile/{label}"), |b| {
            b.iter(|| distribution.quantile(black_box(p)));
        });
    }
    group.finish();
}

fn discrete(
    criterion: &mut Criterion,
    name: &str,
    distribution: &dyn DiscreteDistribution<f64>,
    central: u64,
    tail: u64,
) {
    let mut group = criterion.benchmark_group(name);
    for (label, k) in [("central", central), ("tail", tail)] {
        group.bench_function(format!("pmf/{label}"), |b| {
            b.iter(|| distribution.pmf(black_box(k)));
        });
        group.bench_function(format!("cdf/{label}"), |b| {
            b.iter(|| distribution.cdf(black_box(k)));
        });
    }
    for (label, p) in [("central", 0.3), ("tail", 1e-30)] {
        group.bench_function(format!("quantile/{label}"), |b| {
            b.iter(|| distribution.quantile(black_box(p)));
        });
    }
    group.finish();
}

fn distributions(criterion: &mut Criterion) {
    let normal = Normal::new(2.0, 3.0).expect("valid");
    continuous(criterion, "normal", &normal, 3.1, -100.0);
    let exponential = Exponential::new(0.7).expect("valid");
    continuous(criterion, "exponential", &exponential, 1.3, 700.0);
    let gamma = Gamma::new(4.5, 1.3).expect("valid");
    continuous(criterion, "gamma", &gamma, 5.1, 300.0);
    let chi_square = ChiSquared::new(1e6).expect("valid");
    continuous(criterion, "chi_square_1e6", &chi_square, 1e6 + 900.0, 1.2e6);
    let beta = Beta::new(2.5, 7.0).expect("valid");
    continuous(criterion, "beta", &beta, 0.3, 1e-20);
    let t = StudentT::new(7.5).expect("valid");
    continuous(criterion, "t", &t, 0.8, -1e30);
    let t_large = StudentT::new(1e9).expect("valid");
    continuous(criterion, "t_1e9", &t_large, 0.8, -30.0);
    let fisher = FisherF::new(5.0, 12.0).expect("valid");
    continuous(criterion, "f", &fisher, 1.1, 1e20);
    let binomial = Binomial::new(1000, 0.3).expect("valid");
    discrete(criterion, "binomial", &binomial, 300, 50);
    let poisson = Poisson::new(40.0).expect("valid");
    discrete(criterion, "poisson", &poisson, 40, 200);
}

criterion_group!(benches, distributions);
criterion_main!(benches);
