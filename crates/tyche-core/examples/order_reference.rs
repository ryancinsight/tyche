//! Independent empirical rank oracle and borrowed-query timing.

use std::{hint::black_box, num::NonZeroU64, time::Instant};
use tyche_core::statistics::{EmpiricalProbability, SortedSample};

fn main() {
    const QUERIES: usize = 32_768;
    let values = [-8.0_f64, -2.0, -2.0, 4.0, 9.0, 12.0, 20.0, 100.0];
    let sample = SortedSample::new(&values).expect("sorted");
    let probability = EmpiricalProbability::new(1_u64 << 63, NonZeroU64::MAX)
        .expect("valid probability");
    assert_eq!(
        sample.empirical_quantile(probability).to_bits(),
        9.0_f64.to_bits()
    );
    assert_eq!(sample.median().to_bits(), 6.5_f64.to_bits());
    assert_eq!(
        sample.empirical_iqr().expect("finite").to_bits(),
        14.0_f64.to_bits()
    );
    let values: [f64; 1024] = core::array::from_fn(|index| {
        f64::from(u32::try_from(index).expect("bounded index"))
    });
    let sample = SortedSample::new(&values).expect("sorted");
    for validate_each in [false, true] {
        let mut times = [0_u128; 9];
        for time in &mut times {
            let start = Instant::now();
            for _ in 0..QUERIES {
                let view = if validate_each {
                    SortedSample::new(black_box(&values)).expect("sorted")
                } else {
                    black_box(sample)
                };
                black_box(view.empirical_quantile(black_box(probability)));
            }
            *time = start.elapsed().as_nanos();
        }
        times.sort_unstable();
        println!(
            "validate_each={validate_each} queries={QUERIES} view_bytes={} ns_min={} ns_median={} ns_max={} samples={times:?}",
            core::mem::size_of::<SortedSample<'_, f64>>(),
            times[0],
            times[4],
            times[8],
        );
    }
}
