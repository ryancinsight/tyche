//! Native binary64 interval benchmark with a fixed enumerated oracle.

use core::{mem::size_of_val, num::NonZeroU64};
use std::{hint::black_box, time::Instant};
use tyche_core::uncertainty::BootstrapIntervalPolicy;

const ITERATIONS: usize = 4096;
const SAMPLES: usize = 9;

fn main() {
    let policy =
        BootstrapIntervalPolicy::new(1, NonZeroU64::new(40).expect("positive")).expect("valid");
    let data = [1.0_f64, 2.0, 4.0, 8.0];
    let mut reps: [f64; 256] = core::array::from_fn(|i| {
        (data[i / 64] + data[i / 16 % 4] + data[i / 4 % 4] + data[i % 4]) * 0.25
    });
    reps.sort_unstable_by(f64::total_cmp);
    let jackknife = [14.0 / 3.0, 13.0 / 3.0, 11.0 / 3.0, 7.0 / 3.0];
    let reference = policy.bca(3.75, &reps, &jackknife).expect("defined");
    assert_eq!(reference.interval.lower().to_bits(), 1.75_f64.to_bits());
    assert_eq!(reference.interval.upper().to_bits(), 7.0_f64.to_bits());
    println!(
        "reference_bits={:?}",
        [
            reference.interval.lower().to_bits(),
            reference.interval.upper().to_bits(),
            reference.bias_correction.to_bits(),
            reference.acceleration.to_bits(),
            reference.adjusted_probabilities[0].to_bits(),
            reference.adjusted_probabilities[1].to_bits(),
        ]
    );
    println!(
        "replicate_bytes={} jackknife_bytes={} result_bytes={}",
        size_of_val(&reps),
        size_of_val(&jackknife),
        size_of_val(&reference)
    );
    let run = || {
        for _ in 0..ITERATIONS {
            let result = black_box(policy)
                .bca(black_box(3.75), black_box(&reps), black_box(&jackknife))
                .expect("defined");
            let _ = black_box(result);
        }
    };
    run();
    let mut durations = [0_u128; SAMPLES];
    for duration in &mut durations {
        let start = Instant::now();
        run();
        *duration = start.elapsed().as_nanos();
    }
    durations.sort_unstable();
    println!(
        "iterations={ITERATIONS} ns_min={} ns_median={} ns_max={} samples={durations:?}",
        durations[0],
        durations[SAMPLES / 2],
        durations[SAMPLES - 1]
    );
}
