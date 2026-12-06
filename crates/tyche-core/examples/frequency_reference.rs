//! Analytic frequency covariance and compressed-versus-expanded timing.

use std::{hint::black_box, num::NonZeroU64, time::Instant};
use tyche_core::{Covariance, PopulationVariance, SampleVariance};

fn summarize(compressed: bool, groups: usize) -> Covariance<f64, 2> {
    let mut covariance = Covariance::new();
    let three = NonZeroU64::new(3).expect("positive frequency");
    for _ in 0..groups {
        let first = black_box([1.0, 5.0]);
        let last = black_box([5.0, -3.0]);
        if compressed {
            covariance.update_frequency(&first, three).expect("finite");
        } else {
            for _ in 0..3 {
                covariance.update(&first).expect("finite");
            }
        }
        covariance.update(&last).expect("finite");
    }
    covariance
}

fn measure(compressed: bool) {
    const GROUPS: usize = 131_072;
    let _ = black_box(summarize(compressed, GROUPS));
    let mut timings = [0_u128; 9];
    for time in &mut timings {
        let start = Instant::now();
        let _ = black_box(summarize(compressed, GROUPS));
        *time = start.elapsed().as_nanos();
    }
    timings.sort_unstable();
    println!(
        "compressed={compressed} logical_rows={} state_bytes={} ns_min={} ns_median={} ns_max={} samples={timings:?}",
        GROUPS * 4,
        std::mem::size_of::<Covariance<f64, 2>>(),
        timings[0],
        timings[4],
        timings[8],
    );
}

fn main() {
    let expected = [[3.0_f64, -6.0], [-6.0, 12.0]].map(|row| row.map(f64::to_bits));
    for compressed in [false, true] {
        let covariance = summarize(compressed, 1);
        assert_eq!(covariance.count(), 4);
        assert_eq!(
            covariance.mean().expect("defined").map(f64::to_bits),
            [2.0_f64.to_bits(), 3.0_f64.to_bits()]
        );
        assert_eq!(
            covariance
                .covariance::<PopulationVariance>()
                .expect("defined")
                .map(|row| row.map(f64::to_bits)),
            expected
        );
        assert_eq!(
            covariance.covariance::<SampleVariance>().expect("defined")[0][0].to_bits(),
            4.0_f64.to_bits()
        );
        measure(compressed);
    }
}
