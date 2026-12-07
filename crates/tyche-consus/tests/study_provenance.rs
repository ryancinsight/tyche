//! Independent wire and archive provenance witnesses.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche_consus::{
    ArtifactKey, ConsusArchive, StudyHeader, StudyPayload, StudyProvenance,
    StudyProvenanceError,
};
use tyche_core::{Seed, SplitMix64};

const PROVENANCE: StudyProvenance<'static> = StudyProvenance {
    model: "model",
    model_revision: "r1",
    estimator: "mean",
    estimator_revision: "0.7",
    source: "dataset",
    source_revision: "v2",
};

// Independent wire reference: b"TYCHPROV" + struct.pack("<I", 1)
// followed by six struct.pack("<I", len(field)) + field pairs.
const WIRE: &[u8; 59] = b"TYCHPROV\x01\0\0\0\x05\0\0\0model\x02\0\0\0r1\x04\0\0\0mean\x03\0\0\x000.7\x07\0\0\0dataset\x02\0\0\0v2";

#[test]
fn provenance_matches_independent_wire_and_borrows() {
    assert_eq!(PROVENANCE.encoded_len(), Ok(WIRE.len()));
    let mut encoded = [0_u8; 59];
    PROVENANCE.encode_into(&mut encoded).expect("encode");
    assert_eq!(&encoded, WIRE);
    let decoded = StudyProvenance::decode(&encoded).expect("decode");
    assert_eq!(decoded, PROVENANCE);
    assert_eq!(decoded.model.as_ptr(), encoded[16..].as_ptr());
    assert_eq!(decoded.source_revision.as_ptr(), encoded[57..].as_ptr());
}

#[test]
fn provenance_rejects_malformed_and_preserves_destination() {
    for length in 0..WIRE.len() {
        assert!(StudyProvenance::decode(&WIRE[..length]).is_err());
    }
    let mut trailing = WIRE.to_vec();
    trailing.push(0);
    assert_eq!(
        StudyProvenance::decode(&trailing),
        Err(StudyProvenanceError::InvalidFormat)
    );
    let mut invalid = *WIRE;
    invalid[8] = 2;
    assert_eq!(
        StudyProvenance::decode(&invalid),
        Err(StudyProvenanceError::UnsupportedVersion(2))
    );
    invalid = *WIRE;
    invalid[12..16].fill(0);
    assert_eq!(
        StudyProvenance::decode(&invalid),
        Err(StudyProvenanceError::EmptyField)
    );
    invalid = *WIRE;
    invalid[12..16].fill(255);
    assert!(StudyProvenance::decode(&invalid).is_err());
    invalid = *WIRE;
    invalid[16] = 255;
    assert_eq!(
        StudyProvenance::decode(&invalid),
        Err(StudyProvenanceError::InvalidUtf8)
    );
    let mut short = [0x5a; 58];
    assert_eq!(
        PROVENANCE.encode_into(&mut short),
        Err(StudyProvenanceError::BufferLength)
    );
    assert_eq!(short, [0x5a; 58]);
    let mut exact = [0x5a; 59];
    let empty = StudyProvenance {
        source_revision: "",
        ..PROVENANCE
    };
    assert_eq!(
        empty.encode_into(&mut exact),
        Err(StudyProvenanceError::EmptyField)
    );
    assert_eq!(exact, [0x5a; 59]);
}

#[test]
fn provenance_round_trips_through_consus_archive() {
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    let prefix = ArtifactKey::borrowed("study/provenance").expect("valid");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let inputs = 2.0_f64.to_le_bytes();
    let responses = 6.0_f64.to_le_bytes();
    archive
        .write_study(
            &prefix,
            header,
            StudyPayload {
                metadata: WIRE,
                inputs: &inputs,
                responses: &responses,
            },
        )
        .expect("write");
    let record = archive.read_study_with_limit(&prefix, 75).expect("read");
    assert_eq!(record.metadata, WIRE);
    assert_eq!(
        StudyProvenance::decode(&record.metadata),
        Ok(PROVENANCE)
    );
    assert_eq!(record.inputs, inputs);
    assert_eq!(record.responses, responses);
}
