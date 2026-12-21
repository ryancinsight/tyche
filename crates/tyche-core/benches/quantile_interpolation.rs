//! Type-7 quantile interpolation cost instrument.
//!
//! Times `SortedSample::linear_quantile_with` on a borrowed sorted sample for
//! one query per iteration, across the interpolation regimes: a percentile
//! (`d = 100`, the common non-dyadic case), a dyadic quartile, a checked
//! binary64 `UnitProbability`, each over same-sign data, and the percentile
//! over data straddling zero, where cancellation is possible (tyche #224).
//! Selection and sorting are outside the timed region.

use core::hint::black_box;
use core::num::NonZeroU64;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use tyche_core::statistics::{EmpiricalProbability, SortedSample, UnitProbability};

const LEN: usize = 65_537;

#[expect(clippy::cast_precision_loss, reason = "index below 2^17")]
fn sample(offset: f64) -> Vec<f64> {
    (0..LEN)
        .map(|index| index as f64 * 0.731 + offset)
        .collect()
}

fn rational(numerator: u64, denominator: u64) -> EmpiricalProbability {
    EmpiricalProbability::new(numerator, NonZeroU64::new(denominator).expect("positive"))
        .expect("in range")
}

fn interpolation(criterion: &mut Criterion) {
    let mut group = criterion.benchmark_group("quantile_interpolation");
    group.throughput(Throughput::Elements(1));
    let positive = sample(1.0);
    // Observations 24_248 and 24_249 straddle zero around the 37% rank.
    let straddling = sample(-0.731 * 24_248.5);
    for (name, values) in [("same_sign", &positive), ("straddling", &straddling)] {
        let sorted = SortedSample::new(values).expect("finite sorted");
        group.bench_with_input(
            BenchmarkId::new("percentile_37_100", name),
            &sorted,
            |b, s| {
                b.iter(|| black_box(*s).linear_quantile_with(black_box(rational(37, 100))));
            },
        );
        group.bench_with_input(BenchmarkId::new("quartile_3_4", name), &sorted, |b, s| {
            b.iter(|| black_box(*s).linear_quantile_with(black_box(rational(3, 4))));
        });
        let unit = UnitProbability::new(0.371).expect("in range");
        group.bench_with_input(BenchmarkId::new("unit_0_371", name), &sorted, |b, s| {
            b.iter(|| black_box(*s).linear_quantile_with(black_box(unit)));
        });
    }
    group.finish();
}

criterion_group!(benches, interpolation);
criterion_main!(benches);
