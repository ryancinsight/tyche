//! Comparative streaming covariance instrument; run in release mode.
//!
//! Identical input on each revision, no allocation in the timed loop. The
//! nine sample medians and min/max are descriptive, not confidence intervals.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::{Covariance, PopulationVariance};

const ROWS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn batch<const N: usize>() {
    for _ in 0..BATCHES {
        let mut covariance = Covariance::<f64, N>::new();
        for index in 0..ROWS {
            let value = if index % 2 == 0 { -1.0 } else { 1.0 };
            covariance.update(black_box(&[value; N])).expect("finite");
        }
        let _ = black_box(covariance);
    }
}

fn measure<const N: usize>() {
    // Independent population oracle: half the rows are -1, half +1.
    let mut covariance = Covariance::<f64, N>::new();
    for index in 0..ROWS {
        let value = if index % 2 == 0 { -1.0 } else { 1.0 };
        covariance.update(&[value; N]).expect("finite");
    }
    let matrix = covariance
        .covariance::<PopulationVariance>()
        .expect("defined");
    for row in matrix {
        for entry in row {
            assert!((entry - 1.0).abs() <= 1e-10);
        }
    }
    for mean in covariance.mean().expect("defined") {
        assert!(mean.abs() <= 1e-10);
    }
    batch::<N>();
    let mut timings = [0_u128; SAMPLES];
    for duration in &mut timings {
        let start = Instant::now();
        batch::<N>();
        *duration = start.elapsed().as_nanos();
    }
    timings.sort_unstable();
    println!(
        "width={N} state_bytes={} rows_per_sample={} ns_min={} ns_median={} ns_max={} samples={timings:?}",
        std::mem::size_of::<Covariance<f64, N>>(),
        ROWS * BATCHES,
        timings[0],
        timings[SAMPLES / 2],
        timings[SAMPLES - 1],
    );
}

fn main() {
    measure::<1>();
    measure::<2>();
    measure::<8>();
}
