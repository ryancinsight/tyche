//! Certified scalar moments and descriptive release-mode timing.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::statistics::CheckedMoments;
use tyche_core::{Moments, PopulationVariance, SampleVariance};

const ROWS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn checked_batch() {
    for _ in 0..BATCHES {
        let mut m = CheckedMoments::<f64>::new();
        for i in 0..ROWS {
            m.update(black_box(if i % 2 == 0 { -1.0 } else { 1.0 }))
                .expect("finite");
        }
        let _ = black_box(m);
    }
}

fn legacy_batch() {
    for _ in 0..BATCHES {
        let mut m = Moments::<f64>::new();
        for i in 0..ROWS {
            m.update(black_box(if i % 2 == 0 { -1.0 } else { 1.0 }));
        }
        let _ = black_box(m);
    }
}

fn timings(name: &str, bytes: usize, batch: impl Fn()) {
    batch();
    let mut samples = [0_u128; SAMPLES];
    for elapsed in &mut samples {
        let start = Instant::now();
        batch();
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "{name} state_bytes={bytes} rows={} ns_min={} ns_median={} ns_max={} samples={samples:?}",
        ROWS * BATCHES,
        samples[0],
        samples[SAMPLES / 2],
        samples[SAMPLES - 1]
    );
}

fn main() {
    let mut m = CheckedMoments::<f32>::new();
    for x in [10_000_002.0, 10_000_001.0, 10_000_003.0] {
        m.update(x).expect("finite");
    }
    assert_eq!(
        m.mean().expect("defined").to_bits(),
        10_000_002.0_f32.to_bits()
    );
    assert!(
        (m.standard_deviation::<SampleVariance>().expect("defined") - 1.0).abs()
            <= 8.0 * f32::EPSILON
    );

    let mut checked = CheckedMoments::<f64>::new();
    let mut legacy = Moments::<f64>::new();
    for i in 0..ROWS {
        let x = if i % 2 == 0 { -1.0 } else { 1.0 };
        checked.update(x).expect("finite");
        legacy.update(x);
    }
    for variance in [
        checked.variance::<PopulationVariance>().expect("defined"),
        legacy.variance::<PopulationVariance>().expect("defined"),
    ] {
        assert!((variance - 1.0).abs() < 1e-10);
    }
    timings("legacy", size_of::<Moments<f64>>(), legacy_batch);
    timings("checked", size_of::<CheckedMoments<f64>>(), checked_batch);
}
