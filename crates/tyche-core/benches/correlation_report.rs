//! Squared-Pearson report cost instrument.
//!
//! Times `CorrelationScreening::report`, the finalization of accumulated
//! centered sums, for eight parameters and one or four outputs. Each case runs
//! twice per scalar: the ordinary regime keeps unit-scale coordinates, where
//! the direct quotient of two products applies; the recovery regime scales
//! every coordinate by the reciprocal of the precision's extreme power of two,
//! where `C^2` and `AB` leave the ordinary range and the power-of-two
//! normalized quotient applies (ADR 0007). Criterion's default 3 s warm-up,
//! 5 s measurement and 100-sample analysis report the slope estimate on the
//! `time:` line when available. Read the median point estimate and its 95%
//! confidence interval separately from `median` in `estimates.json`.
//! Save a named baseline with `cargo bench -p tyche-core --bench
//! correlation_report -- --save-baseline report-isolated`. Record the exact
//! revision, command, ISA, core count, core affinity, process priority and
//! load average before and after. Shared-target baselines such as
//! `report-0007` are subject to cache retention and eviction; attach the
//! results and machine-class metadata to the reviewing PR for a durable record.

use core::hint::black_box;

use criterion::measurement::WallTime;
use criterion::{
    BenchmarkGroup, BenchmarkId, Criterion, Throughput, criterion_group, criterion_main,
};
use eunomia::RealField;
use tyche_core::CorrelationScreening;

const OBSERVATIONS: usize = 64;
const PARAMETERS: usize = 8;

/// Scalars with the exponent `j` of the scale `2^j` at which `A*B` of the
/// integer design leaves the ordinary range, as in
/// `tests/main/correlation_range.rs`.
trait ExtremeScale: RealField {
    const EXTREME_EXPONENT: i32;
}

impl ExtremeScale for f32 {
    const EXTREME_EXPONENT: i32 = 40;
}

impl ExtremeScale for f64 {
    const EXTREME_EXPONENT: i32 = 300;
}

/// Integer coordinate in `[-8, 8]` of one observation column, exact in `T`.
/// Over 17 consecutive rows every residue occurs once, so each column has
/// positive variance.
fn level<T: RealField>(row: usize, column: usize) -> T {
    let residue = (row * 7 + column * 13 + 3) % 17;
    T::from_integer(i64::try_from(residue).expect("invariant: a residue modulo 17 fits i64") - 8)
}

fn screening<T: RealField, const OUTPUTS: usize>(
    scale: T,
) -> CorrelationScreening<T, PARAMETERS, OUTPUTS> {
    let mut screening = CorrelationScreening::new();
    for row in 0..OBSERVATIONS {
        let parameters = core::array::from_fn(|column| level::<T>(row, column) * scale);
        let responses = core::array::from_fn(|output| level::<T>(row, PARAMETERS + output) * scale);
        screening
            .update_outputs(&parameters, &responses)
            .expect("finite representable observation");
    }
    screening
}

fn report_regimes<T: ExtremeScale, const OUTPUTS: usize>(
    group: &mut BenchmarkGroup<'_, WallTime>,
    scalar: &str,
) {
    let ordinary = screening::<T, OUTPUTS>(T::ONE);
    let recovery = screening::<T, OUTPUTS>(T::ONE.scale_binary(-T::EXTREME_EXPONENT));
    // The final centered sums of this design remain normal; power-of-two
    // scaling preserves the rounded mantissas (bit-exact scaled multiples in
    // the fixture emulation), not exact real-valued Welford moments. The
    // assertion compares final reports, not every intermediate or stored sum.
    assert_eq!(
        ordinary.report().expect("observations suffice"),
        recovery.report().expect("observations suffice"),
        "{scalar} recovery report must equal the ordinary report",
    );
    group.throughput(Throughput::Elements(
        u64::try_from(PARAMETERS * OUTPUTS).expect("invariant: the cell count fits u64"),
    ));
    for (regime, state) in [("ordinary", ordinary), ("recovery", recovery)] {
        group.bench_function(
            BenchmarkId::new(
                format!("{scalar}_{regime}"),
                format!("{PARAMETERS}x{OUTPUTS}"),
            ),
            |bencher| {
                bencher.iter(|| black_box(state).report().expect("observations suffice"));
            },
        );
    }
}

fn correlation_report(criterion: &mut Criterion) {
    let mut group = criterion.benchmark_group("correlation_report");
    report_regimes::<f32, 1>(&mut group, "f32");
    report_regimes::<f32, 4>(&mut group, "f32");
    report_regimes::<f64, 1>(&mut group, "f64");
    report_regimes::<f64, 4>(&mut group, "f64");
    group.finish();
}

criterion_group!(benches, correlation_report);
criterion_main!(benches);
