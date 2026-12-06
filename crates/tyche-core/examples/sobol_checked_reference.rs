//! Certified Saltelli denominator and native throughput comparison.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::SobolIndices;

const ROWS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn batch() {
    for _ in 0..BATCHES {
        let mut estimator = SobolIndices::<f64, 1>::new();
        for index in 0..ROWS {
            let a = if index % 2 == 0 { -1.0 } else { 1.0 };
            let b = if index % 4 < 2 { -1.0 } else { 1.0 };
            estimator
                .update(black_box(a), black_box(b), &[b])
                .expect("finite row");
        }
        let _ = black_box(estimator);
    }
}

fn main() {
    // Exact M2=2; one recombination has difference +1 and B=1.
    if !std::env::args().any(|arg| arg == "--timing-only") {
        let mut estimator = SobolIndices::<f32, 1>::new();
        for (a, c) in [
            (10_000_001.0, 10_000_002.0),
            (10_000_002.0, 10_000_002.0),
            (10_000_003.0, 10_000_003.0),
        ] {
            estimator.update(a, 1.0, &[c]).expect("finite row");
        }
        let report = estimator.report().expect("three rows");
        assert_eq!(report.total_order()[0].to_bits(), 0.25_f32.to_bits());
        assert_eq!(report.first_order()[0].to_bits(), 0.5_f32.to_bits());
    }
    let mut balanced = SobolIndices::<f64, 1>::new();
    for (a, b) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
        balanced.update(a, b, &[b]).expect("finite row");
    }
    let report = balanced.report().expect("four rows");
    assert_eq!(report.total_order()[0].to_bits(), 1.0_f64.to_bits());
    assert_eq!(report.first_order()[0].to_bits(), 1.0_f64.to_bits());
    batch();
    let mut samples = [0_u128; SAMPLES];
    for duration in &mut samples {
        let start = Instant::now();
        batch();
        *duration = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "rows={} state_bytes={} ns_min={} ns_median={} ns_max={} samples={samples:?}",
        ROWS * BATCHES,
        size_of::<SobolIndices<f64, 1>>(),
        samples[0],
        samples[SAMPLES / 2],
        samples[SAMPLES - 1],
    );
}
