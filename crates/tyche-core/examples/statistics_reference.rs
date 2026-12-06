//! Named M-statistics reference and descriptive scalar frequency timing.

use core::num::NonZeroU64;
use std::hint::black_box;
use std::time::Instant;
use tyche_core::statistics::{CheckedMoments, ReliabilityMoments, SortedSample};
use tyche_core::{Covariance, PopulationVariance, SampleVariance};

const GROUPS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn batch(compressed: bool) {
    let eight = NonZeroU64::new(8).expect("positive");
    for _ in 0..BATCHES {
        let mut m = CheckedMoments::<f64>::new();
        for i in 0..GROUPS {
            let value = black_box(if i % 2 == 0 { -1.0 } else { 1.0 });
            if compressed {
                m.update_frequency(value, eight).expect("finite");
            } else {
                for _ in 0..8 {
                    m.update(value).expect("finite");
                }
            }
        }
        let _ = black_box(m);
    }
}

fn main() {
    let mut scalar = CheckedMoments::<f64>::new();
    for x in [10_000_001.0, 10_000_002.0, 10_000_003.0] {
        scalar.update(x).expect("finite");
    }
    assert_eq!(
        scalar.mean().expect("defined").to_bits(),
        10_000_002.0_f64.to_bits()
    );
    assert!(
        (scalar.variance::<SampleVariance>().expect("defined") - 1.0).abs() <= 8.0 * f64::EPSILON
    );
    let mut pair = Covariance::<f64, 2>::new();
    pair.update_frequency(&[1.0, 5.0], NonZeroU64::new(3).expect("positive"))
        .expect("finite");
    pair.update(&[5.0, -3.0]).expect("finite");
    assert_eq!(
        pair.covariance::<SampleVariance>()
            .expect("defined")
            .map(|row| row.map(f64::to_bits)),
        [[4.0_f64, -8.0], [-8.0, 16.0]].map(|row| row.map(f64::to_bits))
    );

    let mut weighted = ReliabilityMoments::<f64>::new();
    for (x, w) in [(1.0, 1.0), (4.0, 2.0), (7.0, 3.0)] {
        weighted.update(x, w).expect("finite");
    }
    assert!(
        (weighted.reliability_variance().expect("defined") - 90.0 / 11.0).abs()
            <= 128.0 * f64::EPSILON
    );
    let values = [-8.0_f64, -2.0, -2.0, 4.0, 9.0, 12.0, 20.0, 100.0];
    let sample = SortedSample::new(&values).expect("sorted");
    assert_eq!(
        sample
            .median_absolute_deviation()
            .expect("finite")
            .to_bits(),
        8.5_f64.to_bits()
    );
    for compressed in [false, true] {
        let mut m = CheckedMoments::<f64>::new();
        for value in [-1.0, 1.0] {
            if compressed {
                m.update_frequency(value, NonZeroU64::new(8).expect("positive"))
                    .expect("finite");
            } else {
                for _ in 0..8 {
                    m.update(value).expect("finite");
                }
            }
        }
        assert_eq!(m.count(), 16);
        assert!(m.mean().expect("defined").abs() <= 32.0 * f64::EPSILON);
        assert!(
            (m.variance::<PopulationVariance>().expect("defined") - 1.0).abs()
                <= 32.0 * f64::EPSILON
        );
        batch(compressed);
        let mut timings = [0_u128; SAMPLES];
        for elapsed in &mut timings {
            let start = Instant::now();
            batch(compressed);
            *elapsed = start.elapsed().as_nanos();
        }
        timings.sort_unstable();
        println!(
            "compressed={compressed} logical_rows={} state_bytes={} ns_min={} ns_median={} ns_max={} samples={timings:?}",
            GROUPS * BATCHES * 8,
            size_of::<CheckedMoments<f64>>(),
            timings[0],
            timings[SAMPLES / 2],
            timings[SAMPLES - 1],
        );
    }
}
