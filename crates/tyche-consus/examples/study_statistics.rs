//! Measure the composed codec with fixed caller-owned storage.

use core::{hint::black_box, num::NonZeroU64};
use std::time::Instant;
use tyche_consus::{
    StudyCovariance, StudyCovarianceKind, StudyMarginal, StudyMarginals, StudyProvenance,
    StudyStatisticsMetadata, StudyStatisticsSections,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let width = NonZeroU64::new(64).expect("positive");
    let provenance = StudyProvenance {
        model: "m",
        model_revision: "1",
        estimator: "e",
        estimator_revision: "2",
        source: "s",
        source_revision: "3",
    };
    let mut provenance_wire = [0; 42];
    provenance.encode_into(&mut provenance_wire)?;
    let mut packed = vec![0.0; 2080];
    for row in 0..64 {
        packed[row * (row + 1) / 2 + row] = 1.0;
    }
    let mut covariance_wire = vec![0; 16664];
    StudyCovariance::encode_into(
        StudyCovarianceKind::Model,
        width,
        &packed,
        &mut covariance_wire,
    )?;
    let marginal = StudyMarginal::Normal {
        mean: 0.0,
        standard_deviation: 1.0,
    };
    let mut marginal_wire = [0; 1300];
    StudyMarginals::encode_into(width, &[marginal; 64], &mut marginal_wire)?;
    let sections = StudyStatisticsSections {
        provenance: &provenance_wire,
        covariance: &covariance_wire,
        marginals: &marginal_wire,
    };
    // Allocate the reusable caller-owned buffers before timing the codec.
    let mut wire = vec![0; 18042];
    assert_eq!(sections.encoded_len()?, wire.len());
    let mut samples = [0; 9];
    for elapsed in &mut samples {
        let start = Instant::now();
        for _ in 0..4096 {
            black_box(sections).encode_into(width, &mut wire)?;
            let view = StudyStatisticsMetadata::decode(black_box(&wire), width)?;
            assert_eq!(black_box(view.covariance.entry(63, 63)), Some(1.0));
            assert_eq!(black_box(view.marginals.entry(63)), Some(marginal));
        }
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "width=64 wire_bytes={} section_view_bytes={} decoded_view_bytes={}",
        wire.len(),
        core::mem::size_of_val(&sections),
        core::mem::size_of::<StudyStatisticsMetadata<'_>>()
    );
    println!(
        "roundtrips=4096 ns_min={} ns_median={} ns_max={} samples={samples:?}",
        samples[0], samples[4], samples[8]
    );
    Ok(())
}
