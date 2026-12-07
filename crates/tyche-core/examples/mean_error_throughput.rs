//! Descriptive native timing of IID mean standard-error finalization.

use core::mem::size_of;
use std::{hint::black_box, time::Instant};
use tyche_core::{CheckedMoments, SampleVariance};

const QUERIES: usize = 524_288;
const SAMPLES: usize = 9;

fn timings(name: &str, mut query: impl FnMut() -> f64) {
    let _ = black_box(query());
    let mut durations = [0_u128; SAMPLES];
    for duration in &mut durations {
        let start = Instant::now();
        for _ in 0..QUERIES {
            let _ = black_box(query());
        }
        *duration = start.elapsed().as_nanos();
    }
    durations.sort_unstable();
    println!(
        "{name} queries={QUERIES} ns_min={} ns_median={} ns_max={} samples={durations:?}",
        durations[0],
        durations[SAMPLES / 2],
        durations[SAMPLES - 1]
    );
}

fn main() {
    let mut moments = CheckedMoments::<f64>::new();
    for value in [0.0, 0.0, 0.0, 4.0] {
        moments.update(value).expect("finite");
    }
    let reference = || {
        black_box(&moments)
            .standard_deviation::<SampleVariance>()
            .expect("finite")
            / 2.0
    };
    let candidate = || {
        black_box(&moments)
            .iid_mean_standard_error()
            .expect("finite")
    };
    assert_eq!(reference().to_bits(), 1.0_f64.to_bits());
    assert_eq!(candidate().to_bits(), reference().to_bits());
    println!("state_bytes={}", size_of::<CheckedMoments<f64>>());
    timings("known_count_reference", reference);
    timings("iid_mean_standard_error", candidate);
}
