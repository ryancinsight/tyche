//! Packed covariance wire size and native codec timing, without I/O.

use core::num::NonZeroU64;
use std::{hint::black_box, time::Instant};
use tyche_consus::{StudyCovariance, StudyCovarianceKind};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let width = NonZeroU64::new(64).expect("positive");
    let entries = 64 * 65 / 2;
    let packed = vec![1.0_f64; entries];
    let mut wire = vec![0; StudyCovariance::encoded_len(width)?];
    assert_eq!(wire.len(), 16_664);
    let mut samples = [0_u128; 9];
    for elapsed in &mut samples {
        let start = Instant::now();
        for _ in 0..4096 {
            StudyCovariance::encode_into(
                StudyCovarianceKind::Model,
                width,
                black_box(&packed),
                &mut wire,
            )?;
            let view = StudyCovariance::decode(black_box(&wire), width)?;
            assert_eq!(
                black_box(view.entry(63, 0)).map(f64::to_bits),
                Some(1.0_f64.to_bits())
            );
        }
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "width=64 packed_entries={entries} wire_bytes={} dense_payload_bytes=32768",
        wire.len()
    );
    println!(
        "roundtrips=4096 ns_min={} ns_median={} ns_max={} samples={samples:?}",
        samples[0], samples[4], samples[8]
    );
    Ok(())
}
