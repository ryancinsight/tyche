//! Independent rational and wire covariance references.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche_consus::{
    ArtifactKey, ConsusArchive, StudyCovariance, StudyCovarianceError, StudyCovarianceKind,
    StudyHeader, StudyPayload,
};
use tyche_core::{Seed, SplitMix64};

// Exact sample covariance of (1,3), (2,1), (3,-1) is [[1,-2],[-2,4]].
// Python struct.pack("<8sIIQ3d", b"TYCHCOVR", 1, 3, 2, 1., -2., 4.)
const WIRE: [u8; 48] = [
    84, 89, 67, 72, 67, 79, 86, 82, 1, 0, 0, 0, 3, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 240, 63, 0, 0, 0, 0, 0, 0, 0, 192, 0, 0, 0, 0, 0, 0, 16, 64,
];

fn width() -> NonZeroU64 {
    NonZeroU64::new(2).expect("positive")
}

#[test]
fn covariance_matches_independent_wire_and_symmetry() {
    let mut output = [0; 48];
    assert_eq!(StudyCovariance::encoded_len(width()), Ok(48));
    StudyCovariance::encode_into(
        StudyCovarianceKind::Sample,
        width(),
        &[1.0, -2.0, 4.0],
        &mut output,
    )
    .expect("encode");
    assert_eq!(output, WIRE);
    let view = StudyCovariance::decode(&output, width()).expect("decode");
    assert_eq!(view.kind(), StudyCovarianceKind::Sample);
    assert_eq!(view.width(), 2);
    for (row, col, expected) in [(0, 0, 1.0_f64), (0, 1, -2.0), (1, 0, -2.0), (1, 1, 4.0)] {
        assert_eq!(
            view.entry(row, col).map(f64::to_bits),
            Some(expected.to_bits())
        );
    }
    assert_eq!(view.entry(usize::MAX, 0), None);
    assert_eq!(view.entry(0, 2), None);
}

#[test]
fn covariance_rejects_invalid_shape_and_values_atomically() {
    for length in 0..WIRE.len() {
        assert!(StudyCovariance::decode(&WIRE[..length], width()).is_err());
    }
    let mut trailing = WIRE.to_vec();
    trailing.push(0);
    assert!(StudyCovariance::decode(&trailing, width()).is_err());
    assert!(matches!(
        StudyCovariance::decode(&WIRE, NonZeroU64::MIN),
        Err(StudyCovarianceError::WidthMismatch)
    ));
    let mut malformed = WIRE;
    malformed[8] = 2;
    assert!(matches!(
        StudyCovariance::decode(&malformed, width()),
        Err(StudyCovarianceError::UnsupportedVersion(2))
    ));
    malformed = WIRE;
    malformed[12] = 4;
    assert!(matches!(
        StudyCovariance::decode(&malformed, width()),
        Err(StudyCovarianceError::UnknownKind(4))
    ));
    malformed = WIRE;
    malformed[24..32].copy_from_slice(&(-1.0_f64).to_le_bytes());
    assert!(matches!(
        StudyCovariance::decode(&malformed, width()),
        Err(StudyCovarianceError::NegativeVariance)
    ));
    malformed = WIRE;
    malformed[32..40].copy_from_slice(&f64::NAN.to_le_bytes());
    assert!(matches!(
        StudyCovariance::decode(&malformed, width()),
        Err(StudyCovarianceError::NonFinite)
    ));
    let mut output = [0x5a; 48];
    assert_eq!(
        StudyCovariance::encode_into(
            StudyCovarianceKind::Sample,
            width(),
            &[1.0, -2.0, -1.0],
            &mut output
        ),
        Err(StudyCovarianceError::NegativeVariance)
    );
    assert_eq!(output, [0x5a; 48]);
    assert_eq!(
        StudyCovariance::encode_into(
            StudyCovarianceKind::Sample,
            width(),
            &[1.0, -2.0],
            &mut output
        ),
        Err(StudyCovarianceError::Length)
    );
    assert_eq!(output, [0x5a; 48]);
    assert!(StudyCovariance::encoded_len(NonZeroU64::MAX).is_err());
}

#[test]
fn covariance_section_roundtrips_through_consus() {
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    let prefix = ArtifactKey::borrowed("study/covariance").expect("key");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::new(3).expect("positive"),
        input_columns: width(),
        output_columns: NonZeroU64::MIN,
    };
    let inputs = [1.0_f64, 3.0, 2.0, 1.0, 3.0, -1.0]
        .map(f64::to_le_bytes)
        .concat();
    let responses = [3.0_f64, 1.0, -1.0].map(f64::to_le_bytes).concat();
    archive
        .write_study(
            &prefix,
            header,
            StudyPayload {
                metadata: &WIRE,
                inputs: &inputs,
                responses: &responses,
            },
        )
        .expect("write");
    let record = archive.read_study_with_limit(&prefix, 120).expect("read");
    assert_eq!(record.metadata, WIRE);
    let view =
        StudyCovariance::decode(&record.metadata, record.header.input_columns).expect("decode");
    assert_eq!(
        view.entry(0, 1).map(f64::to_bits),
        Some((-2.0_f64).to_bits())
    );
    assert_eq!(record.inputs, inputs);
    assert_eq!(record.responses, responses);
}
