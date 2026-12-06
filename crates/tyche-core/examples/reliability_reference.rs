//! Reliability-weighted reference and descriptive native timing.

use std::{hint::black_box, time::Instant};
use tyche_core::Covariance;
use tyche_core::statistics::ReliabilityMoments;

const ROWS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn weighted_batch() {
    for _ in 0..BATCHES {
        let mut m = ReliabilityMoments::<f64>::new();
        for i in 0..ROWS {
            let x = if i % 2 == 0 { -1.0 } else { 1.0 };
            m.update(black_box(x), black_box(1.0)).expect("finite");
        }
        let _ = black_box(m);
    }
}

fn ordinary_batch() {
    for _ in 0..BATCHES {
        let mut m = Covariance::<f64, 1>::new();
        for i in 0..ROWS {
            let x = if i % 2 == 0 { -1.0 } else { 1.0 };
            m.update(black_box(&[x])).expect("finite");
        }
        let _ = black_box(m);
    }
}

fn measure(name: &str, bytes: usize, batch: impl Fn()) {
    batch();
    let mut samples = [0_u128; SAMPLES];
    for sample in &mut samples {
        let start = Instant::now();
        batch();
        *sample = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "{name} state_bytes={bytes} observations={} ns_min={} ns_median={} ns_max={} samples={samples:?}",
        ROWS * BATCHES,
        samples[0],
        samples[SAMPLES / 2],
        samples[SAMPLES - 1]
    );
}

fn main() {
    let mut m = ReliabilityMoments::<f64>::new();
    for (value, weight) in [(1.0, 1.0), (4.0, 2.0), (7.0, 3.0)] {
        m.update(value, weight).expect("valid");
    }
    for (actual, expected) in [
        (m.mean().expect("defined"), 5.0),
        (m.population_variance().expect("defined"), 5.0),
        (m.reliability_variance().expect("defined"), 90.0 / 11.0),
        (m.effective_sample_size().expect("defined"), 18.0 / 7.0),
    ] {
        assert!((actual - expected).abs() <= 32.0 * f64::EPSILON * (1.0 + expected.abs()));
    }
    measure("ordinary", size_of::<Covariance<f64, 1>>(), ordinary_batch);
    measure(
        "reliability",
        size_of::<ReliabilityMoments<f64>>(),
        weighted_batch,
    );
}
