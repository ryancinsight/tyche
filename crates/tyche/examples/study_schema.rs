//! Persist and recover a hand-derived study using the actual Consus adapter.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche::{
    ArtifactKey, ConsusArchive, Seed, SplitMix64, StudyCovariance, StudyCovarianceKind,
    StudyHeader, StudyMarginal, StudyMarginals, StudyPayload, StudyProvenance,
    StudyStatisticsSections,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let prefix = ArtifactKey::borrowed("studies/example")?;
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::new(2).expect("positive"),
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let inputs = [1.0_f64.to_le_bytes(), 2.0_f64.to_le_bytes()].concat();
    let responses = [3.0_f64.to_le_bytes(), 6.0_f64.to_le_bytes()].concat();
    let provenance = StudyProvenance {
        model: "triple",
        model_revision: "1",
        estimator: "identity",
        estimator_revision: "1",
        source: "example",
        source_revision: "1",
    };
    let mut provenance_wire = vec![0; provenance.encoded_len()?];
    provenance.encode_into(&mut provenance_wire)?;
    // Sample covariance of the input values 1 and 2: (0.25 + 0.25)/(2-1).
    let mut covariance_wire = [0; 32];
    StudyCovariance::encode_into(
        StudyCovarianceKind::Sample,
        header.input_columns,
        &[0.5],
        &mut covariance_wire,
    )?;
    // Observed inputs alone do not establish a parametric marginal law.
    let mut marginal_wire = [0; 40];
    StudyMarginals::encode_into(
        header.input_columns,
        &[StudyMarginal::Unspecified],
        &mut marginal_wire,
    )?;
    let sections = StudyStatisticsSections {
        provenance: &provenance_wire,
        covariance: &covariance_wire,
        marginals: &marginal_wire,
    };
    let mut metadata = vec![0; sections.encoded_len()?];
    sections.encode_into(header.input_columns, &mut metadata)?;
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    archive.write_study_statistics(
        &prefix,
        header,
        StudyPayload {
            metadata: &metadata,
            inputs: &inputs,
            responses: &responses,
        },
    )?;
    let recovered = archive.read_study_statistics_with_limit(&prefix, metadata.len() + 32)?;
    assert_eq!(recovered.header, header);
    let statistics = recovered.statistics_metadata()?;
    assert_eq!(statistics.provenance, provenance);
    assert_eq!(statistics.covariance.kind(), StudyCovarianceKind::Sample);
    assert_eq!(statistics.covariance.entry(0, 0), Some(0.5));
    assert_eq!(
        statistics.marginals.entry(0),
        Some(StudyMarginal::Unspecified)
    );
    assert_eq!(recovered.inputs, inputs);
    assert_eq!(recovered.responses, responses);
    Ok(())
}
