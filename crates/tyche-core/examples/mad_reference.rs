//! Independent sorted-distance MAD reference and allocation-free timing.

use std::{hint::black_box, time::Instant};
use tyche_core::statistics::SortedSample;

const N: usize = 4096;
const BATCHES: usize = 128;
const SAMPLES: usize = 9;

fn sorted_oracle(values: &[f64], scratch: &mut [f64]) -> f64 {
    let center = f64::midpoint(values[N / 2 - 1], values[N / 2]);
    for (d, x) in scratch.iter_mut().zip(values) {
        *d = (*x - center).abs();
    }
    scratch.sort_unstable_by(f64::total_cmp);
    f64::midpoint(scratch[N / 2 - 1], scratch[N / 2])
}

fn timing(label: &str, mut batch: impl FnMut()) {
    batch();
    let mut samples = [0_u128; SAMPLES];
    for elapsed in &mut samples {
        let start = Instant::now();
        batch();
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "{label} queries={BATCHES} n={N} ns_min={} ns_median={} ns_max={} samples={samples:?}",
        samples[0],
        samples[SAMPLES / 2],
        samples[SAMPLES - 1]
    );
}

fn main() {
    let values: Vec<f64> = (0..N)
        .map(|i| f64::from(u32::try_from(i).expect("small fixture")))
        .collect();
    let sample = SortedSample::new(&values).expect("sorted");
    let mut scratch = vec![0.0; N];
    // Uniform integers 0..4095 have exact median 2047.5 and MAD 1024.
    assert_eq!(
        sample
            .median_absolute_deviation()
            .expect("finite")
            .to_bits(),
        1024.0_f64.to_bits()
    );
    assert_eq!(
        sorted_oracle(&values, &mut scratch).to_bits(),
        1024.0_f64.to_bits()
    );
    timing("sorted scratch", || {
        for _ in 0..BATCHES {
            black_box(sorted_oracle(black_box(&values), &mut scratch));
        }
    });
    timing("two-run median", || {
        for _ in 0..BATCHES {
            black_box(
                black_box(sample)
                    .median_absolute_deviation()
                    .expect("finite"),
            );
        }
    });
    println!(
        "sort_scratch_bytes={} borrowed_view_bytes={}",
        size_of_val(scratch.as_slice()),
        size_of_val(&sample)
    );
}
