//! Independent wire reference and strict validation for archived marginals.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche_consus::{
    ArtifactKey, ConsusArchive, StudyHeader, StudyMarginal, StudyMarginalError, StudyMarginals,
    StudyPayload,
};
use tyche_core::{Seed, SplitMix64};

// Python struct.pack("<8sIQIddIddIddIdd", b"TYCHDIST", 1, 4,
//                    0, 0., 0., 1, -2., 0., 2, 1., 5., 3, 3., 2.)
const WIRE: [u8; 100] = [
    84, 89, 67, 72, 68, 73, 83, 84, 1, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 192, 0, 0, 0, 0, 0, 0, 0, 0,
    2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 240, 63, 0, 0, 0, 0, 0, 0, 20, 64, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    8, 64, 0, 0, 0, 0, 0, 0, 0, 64,
];
const MARGINALS: [StudyMarginal; 4] = [
    StudyMarginal::Unspecified,
    StudyMarginal::Fixed(-2.0),
    StudyMarginal::Uniform {
        lower: 1.0,
        upper: 5.0,
    },
    StudyMarginal::Normal {
        mean: 3.0,
        standard_deviation: 2.0,
    },
];

fn width() -> NonZeroU64 {
    NonZeroU64::new(4).expect("positive")
}

#[test]
fn marginals_match_independent_wire() {
    let mut output = [0; 100];
    assert_eq!(StudyMarginals::encoded_len(width()), Ok(WIRE.len()));
    StudyMarginals::encode_into(width(), &MARGINALS, &mut output).expect("encode");
    assert_eq!(output, WIRE);
    let view = StudyMarginals::decode(&WIRE, width()).expect("decode");
    assert_eq!(view.width(), 4);
    for (index, expected) in MARGINALS.into_iter().enumerate() {
        assert_eq!(view.entry(index), Some(expected));
    }
    assert_eq!(view.entry(4), None);
    assert_eq!(view.entry(usize::MAX), None);
}

#[test]
fn marginals_reject_invalid_parameters_atomically() {
    for n in 0..WIRE.len() {
        assert!(StudyMarginals::decode(&WIRE[..n], width()).is_err());
    }
    let mut trailing = WIRE.to_vec();
    trailing.push(0);
    assert!(StudyMarginals::decode(&trailing, width()).is_err());
    assert!(matches!(
        StudyMarginals::decode(&WIRE, NonZeroU64::MIN),
        Err(StudyMarginalError::WidthMismatch)
    ));
    for (offset, value) in [(92, 0.0_f64), (92, -1.0), (92, f64::NAN), (72, 1.0)] {
        let mut malformed = WIRE;
        malformed[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
        assert!(matches!(
            StudyMarginals::decode(&malformed, width()),
            Err(StudyMarginalError::InvalidParameter)
        ));
    }
    let mut malformed = WIRE;
    malformed[8] = 2;
    assert!(matches!(
        StudyMarginals::decode(&malformed, width()),
        Err(StudyMarginalError::UnsupportedVersion(2))
    ));
    malformed = WIRE;
    malformed[20] = 4;
    assert!(matches!(
        StudyMarginals::decode(&malformed, width()),
        Err(StudyMarginalError::UnknownKind(4))
    ));
    malformed = WIRE;
    malformed[39] = 128;
    assert!(matches!(
        StudyMarginals::decode(&malformed, width()),
        Err(StudyMarginalError::InvalidParameter)
    ));
    let mut output = [0x5a; 100];
    let mut invalid = MARGINALS;
    invalid[3] = StudyMarginal::Normal {
        mean: 3.0,
        standard_deviation: 0.0,
    };
    assert_eq!(
        StudyMarginals::encode_into(width(), &invalid, &mut output),
        Err(StudyMarginalError::InvalidParameter)
    );
    assert_eq!(output, [0x5a; 100]);
    assert_eq!(
        StudyMarginals::encode_into(width(), &MARGINALS[..3], &mut output),
        Err(StudyMarginalError::WidthMismatch)
    );
    assert_eq!(output, [0x5a; 100]);
    assert!(StudyMarginals::encoded_len(NonZeroU64::MAX).is_err());
}

#[test]
fn marginals_roundtrip_through_consus() {
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    let prefix = ArtifactKey::borrowed("study/marginals").expect("key");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: width(),
        output_columns: NonZeroU64::MIN,
    };
    let inputs = [0.0_f64, -2.0, 3.0, 3.0].map(f64::to_le_bytes).concat();
    let responses = 4.0_f64.to_le_bytes();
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
    let record = archive.read_study_with_limit(&prefix, 140).expect("read");
    let view = StudyMarginals::decode(&record.metadata, record.header.input_columns)
        .expect("decode");
    assert_eq!(record.metadata, WIRE);
    assert_eq!(view.entry(3), Some(MARGINALS[3]));
    assert_eq!(record.inputs, inputs);
    assert_eq!(record.responses, responses);
}
