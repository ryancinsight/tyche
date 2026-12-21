//! Exercise the borrowed codec using fixed caller-owned storage.

use core::{hint::black_box, num::NonZeroU64};
use std::time::Instant;
use tyche_consus::{StudyMarginal, StudyMarginals};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let width = NonZeroU64::new(64).expect("positive");
    let marginal = StudyMarginal::Normal {
        mean: 3.0,
        standard_deviation: 2.0,
    };
    let descriptors = [marginal; 64];
    let mut wire = [0; 1300];
    assert_eq!(StudyMarginals::encoded_len(width)?, wire.len());
    let mut samples = [0; 9];
    for elapsed in &mut samples {
        let start = Instant::now();
        for _ in 0..4096 {
            StudyMarginals::encode_into(width, black_box(&descriptors), &mut wire)?;
            let view = StudyMarginals::decode(black_box(&wire), width)?;
            assert_eq!(black_box(view.entry(63)), Some(marginal));
        }
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "width=64 wire_bytes={} descriptor_bytes={} view_bytes={}",
        wire.len(),
        core::mem::size_of_val(&descriptors),
        core::mem::size_of::<StudyMarginals<'_>>()
    );
    println!(
        "roundtrips=4096 ns_min={} ns_median={} ns_max={} samples={samples:?}",
        samples[0], samples[4], samples[8]
    );
    Ok(())
}
