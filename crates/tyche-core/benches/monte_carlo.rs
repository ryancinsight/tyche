//! Monte Carlo propagation cost instrument.
//!
//! Times `propagate_monte_carlo` over 10 batches of 1000 draws for 1, 4 and
//! 8 inputs, sources and outputs with a cheap linear model, so the cost
//! shown is the sampler and the checked moments, not the model.
//! `naive` draws the same number of normals with one `StandardNormal::at`
//! call per source and keeps plain sums of `y` and `y²`, the floor that an
//! unchecked loop without standard errors would reach.

use core::hint::black_box;
use core::num::NonZeroU64;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use tyche_core::sampling::{Seed, SplitMix64, StandardNormal};
use tyche_core::uncertainty::{CorrelatedGaussian, MonteCarloPolicy, propagate_monte_carlo};

const BATCHES: u64 = 10;
const BATCH: u64 = 1_000;

#[expect(clippy::cast_precision_loss, reason = "small indices")]
fn factor<const N: usize>() -> [[f64; N]; N] {
    core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            if column <= row {
                1.0 / (1.0 + (row + column) as f64)
            } else {
                0.0
            }
        })
    })
}

fn model<const N: usize>(x: &[f64; N]) -> [f64; N] {
    core::array::from_fn(|output| x[output] + 0.5 * x[(output + 1) % N])
}

fn sampled<const N: usize>(input: &CorrelatedGaussian<f64, N, N>) -> [f64; N] {
    let policy = MonteCarloPolicy::<f64, SplitMix64>::fixed(
        Seed::new(1),
        NonZeroU64::new(BATCH).expect("positive"),
        BATCHES,
    )
    .expect("valid");
    *propagate_monte_carlo(input, &policy, model::<N>)
        .expect("finite")
        .mean()
}

fn naive<const N: usize>(input: &CorrelatedGaussian<f64, N, N>) -> [f64; N] {
    let mut sums = [[0.0; N]; 2];
    for sample in 0..BATCHES * BATCH {
        let mut z = [0.0; N];
        for (draw, slot) in (0_u64..).zip(&mut z) {
            *slot = StandardNormal::<f64, SplitMix64>::at(Seed::new(1), sample, draw);
        }
        let x: [f64; N] = core::array::from_fn(|row| {
            input.mean()[row]
                + input.factor()[row]
                    .iter()
                    .zip(&z)
                    .map(|(l, z)| l * z)
                    .sum::<f64>()
        });
        for (output, value) in model(&x).into_iter().enumerate() {
            sums[0][output] += value;
            sums[1][output] += value * value;
        }
    }
    sums[0]
}

fn widths<const N: usize>(criterion: &mut Criterion) {
    let input = CorrelatedGaussian::new([0.25; N], factor::<N>()).expect("finite");
    let mut group = criterion.benchmark_group("monte_carlo_10k_draws");
    group.bench_with_input(BenchmarkId::new("propagate", N), &input, |bench, input| {
        bench.iter(|| sampled(black_box(input)));
    });
    group.bench_with_input(BenchmarkId::new("naive", N), &input, |bench, input| {
        bench.iter(|| naive(black_box(input)));
    });
    group.finish();
}

fn monte_carlo(criterion: &mut Criterion) {
    widths::<1>(criterion);
    widths::<4>(criterion);
    widths::<8>(criterion);
}

criterion_group!(benches, monte_carlo);
criterion_main!(benches);
