//! Persist and recover a hand-derived study using the actual Consus adapter.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche::{ArtifactKey, ConsusArchive, Seed, SplitMix64, StudyHeader, StudyPayload};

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
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    archive.write_study(
        &prefix,
        header,
        StudyPayload {
            metadata: b"model=x*3;unit=Pa",
            inputs: &inputs,
            responses: &responses,
        },
    )?;
    // 17 metadata bytes plus two 16-byte arrays.
    let recovered = archive.read_study_with_limit(&prefix, 49)?;
    assert_eq!(recovered.header, header);
    assert_eq!(recovered.metadata.as_slice(), b"model=x*3;unit=Pa");
    assert_eq!(recovered.inputs, inputs);
    assert_eq!(recovered.responses, responses);
    Ok(())
}
