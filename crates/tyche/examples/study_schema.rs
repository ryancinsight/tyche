//! Persist and recover a hand-derived study using the actual Consus adapter.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche::{
    ArtifactKey, ConsusArchive, Seed, SplitMix64, StudyHeader, StudyPayload, StudyProvenance,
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
    let mut metadata = vec![0; provenance.encoded_len()?];
    provenance.encode_into(&mut metadata)?;
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    archive.write_study(
        &prefix,
        header,
        StudyPayload {
            metadata: &metadata,
            inputs: &inputs,
            responses: &responses,
        },
    )?;
    let recovered = archive.read_study_with_limit(&prefix, metadata.len() + 32)?;
    assert_eq!(recovered.header, header);
    assert_eq!(StudyProvenance::decode(&recovered.metadata)?, provenance);
    assert_eq!(recovered.inputs, inputs);
    assert_eq!(recovered.responses, responses);
    Ok(())
}
