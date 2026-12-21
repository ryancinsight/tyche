//! Independent Rust consumer of the physical archive and exact Aequitas revision.

use aequitas::systems::{
    ct::{HuDifference, StandardHu},
    si::{dimensions, units},
};
use consus_zarr::{InMemoryStore, Store};
use core::num::NonZeroU64;
use tyche_consus::{
    ArtifactKey, ConsusArchive, CoordinateDescriptor, StudyArchiveError, StudyCoordinates,
    StudyCovariance, StudyCovarianceKind, StudyHeader, StudyMarginal, StudyMarginals,
    StudyMetadata, StudyMetadataError, StudyPayload, StudyProvenance, StudyStatisticsSections,
};
use tyche_core::{Seed, SplitMix64};

/// Git commit of the registry Aequitas 0.12.0 package (its `.cargo_vcs_info.json`).
const REVISION: [u8; 20] = [
    0x23, 0xa0, 0x50, 0xd6, 0xf4, 0xfe, 0x42, 0x09, 0x36, 0x14, 0x18, 0xc1, 0x16, 0xc1, 0xfd, 0x60,
    0x1f, 0x74, 0x6e, 0x7a,
];
/// Git commit of the registry Aequitas 0.8.0 package, the pin #208 recorded.
const REGISTRY_0_8_REVISION: [u8; 20] = [
    0xcf, 0xfa, 0x7e, 0x7d, 0x53, 0xf3, 0x1d, 0x62, 0x93, 0x94, 0x6c, 0xed, 0x8e, 0x21, 0x1c, 0x99,
    0xcd, 0xf3, 0x8d, 0xfd,
];
const CANDIDATE_REVISION: [u8; 20] = [
    0x68, 0x36, 0x07, 0xde, 0x66, 0x7a, 0x7b, 0x1b, 0xec, 0xc7, 0x68, 0x29, 0xba, 0x91, 0xa4, 0x9d,
    0x29, 0xbc, 0xe3, 0x11,
];
const PREVIOUS_REVISION: [u8; 20] = [
    0x2e, 0xb4, 0xe2, 0x33, 0x6a, 0x59, 0x5d, 0xf6, 0x0e, 0x49, 0x8e, 0x0c, 0xb2, 0xca, 0xd8, 0xa6,
    0x8b, 0x5c, 0x25, 0xbd,
];
const INPUTS: [CoordinateDescriptor; 2] = [
    CoordinateDescriptor::affine::<dimensions::ThermodynamicTemperature, units::Celsius>(),
    CoordinateDescriptor::linear::<dimensions::Length, units::Inch>(),
];
const RESPONSES: [CoordinateDescriptor; 2] = [StandardHu::DESCRIPTOR, HuDifference::DESCRIPTOR];
const EXPECTED: StudyCoordinates<'static> = StudyCoordinates {
    provider_revision: REVISION,
    inputs: &INPUTS,
    responses: &RESPONSES,
};

fn header() -> StudyHeader {
    StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: NonZeroU64::new(2).expect("positive"),
        output_columns: NonZeroU64::new(2).expect("positive"),
    }
}

fn statistical_payload() -> [u8; 186] {
    let width = header().input_columns;
    let provenance = StudyProvenance {
        model: "m",
        model_revision: "1",
        estimator: "e",
        estimator_revision: "2",
        source: "s",
        source_revision: "3",
    };
    let mut provenance_wire = [0; 42];
    provenance
        .encode_into(&mut provenance_wire)
        .expect("provenance");
    let mut covariance = [0; 48];
    StudyCovariance::encode_into(
        StudyCovarianceKind::Model,
        width,
        &[4.0, -2.0, 1.0],
        &mut covariance,
    )
    .expect("covariance");
    let mut marginals = [0; 60];
    StudyMarginals::encode_into(
        width,
        &[
            StudyMarginal::Normal {
                mean: 0.0,
                standard_deviation: 2.0,
            },
            StudyMarginal::Normal {
                mean: 1.0,
                standard_deviation: 1.0,
            },
        ],
        &mut marginals,
    )
    .expect("marginals");
    let mut wire = [0; 186];
    StudyStatisticsSections {
        provenance: &provenance_wire,
        covariance: &covariance,
        marginals: &marginals,
    }
    .encode_into(width, &mut wire)
    .expect("statistical envelope");
    wire
}

fn fixture_bytes(statistics: &[u8; 186]) -> Vec<u8> {
    // Independent wire construction using physical constants and the two
    // published layouts. This calls neither provider nor Tyche encoders.
    let mut bytes = b"TYCHMETA".to_vec();
    bytes.extend_from_slice(&1_u32.to_le_bytes());
    bytes.extend_from_slice(&REVISION);
    bytes.extend_from_slice(&186_u64.to_le_bytes());
    bytes.extend_from_slice(statistics);
    for (axes, kind, scale, offset, name) in [
        (
            [0, 0, 0, 0, 1, 0, 0],
            1,
            1.0_f64,
            273.15_f64,
            "absolute_temperature",
        ),
        ([1, 0, 0, 0, 0, 0, 0], 0, 0.0254_f64, 0.0, "base"),
        ([0; 7], 1, 1.0, 0.0, "standard_hu"),
        ([0; 7], 0, 1.0, 0.0, "hu_difference"),
    ] {
        let length = u16::try_from(33 + name.len()).expect("fixture descriptor length");
        bytes.extend_from_slice(&length.to_le_bytes());
        bytes.extend_from_slice(b"AEQCOORD");
        bytes.push(1);
        bytes.extend_from_slice(&axes);
        bytes.push(kind);
        bytes.extend_from_slice(&scale.to_le_bytes());
        bytes.extend_from_slice(&offset.to_le_bytes());
        bytes.extend_from_slice(name.as_bytes());
    }
    bytes
}

#[test]
fn physical_envelope_roundtrip_preserves_declared_coordinates() {
    let statistics = statistical_payload();
    let expected = fixture_bytes(&statistics);
    let mut encoded = vec![0; EXPECTED.encoded_len(&statistics).expect("length")];
    EXPECTED
        .encode_into(header(), &statistics, &mut encoded)
        .expect("encode");
    assert_eq!(encoded, expected);

    let metadata = StudyMetadata::decode(&expected, header(), EXPECTED).expect("decode");
    assert_eq!(metadata.coordinates.provider_revision, REVISION);
    assert_eq!(metadata.coordinates.inputs, INPUTS);
    assert_eq!(metadata.coordinates.responses, RESPONSES);
    assert_eq!(metadata.statistics.covariance.entry(0, 1), Some(-2.0));
    assert_eq!(
        metadata.statistics.marginals.entry(0),
        Some(StudyMarginal::Normal {
            mean: 0.0,
            standard_deviation: 2.0
        }),
    );
}

#[test]
fn physical_envelope_rejects_wrong_revision_shape_and_order() {
    let statistics = statistical_payload();
    let expected = fixture_bytes(&statistics);
    for length in 0..expected.len() {
        assert!(StudyMetadata::decode(&expected[..length], header(), EXPECTED).is_err());
    }
    let mut extra = expected.clone();
    extra.push(0);
    assert!(matches!(
        StudyMetadata::decode(&extra, header(), EXPECTED),
        Err(StudyMetadataError::Framing)
    ));
    extra[8] = 2;
    assert!(matches!(
        StudyMetadata::decode(&extra, header(), EXPECTED),
        Err(StudyMetadataError::UnsupportedVersion(2))
    ));
    // Every historical provider pin remains a distinct archive identity, even
    // though its physical descriptor wire format matches this release: the
    // AEQCOORD v1 records for these four columns are byte-identical from
    // Aequitas 0.8.0 through 0.12.0.
    for revision in [PREVIOUS_REVISION, CANDIDATE_REVISION, REGISTRY_0_8_REVISION] {
        let mut previous = expected.clone();
        previous[12..32].copy_from_slice(&revision);
        assert!(matches!(
            StudyMetadata::decode(&previous, header(), EXPECTED),
            Err(StudyMetadataError::ProviderRevision)
        ));
        let historical = StudyCoordinates {
            provider_revision: revision,
            ..EXPECTED
        };
        let recovered = StudyMetadata::decode(&previous, header(), historical).expect("historical");
        assert_eq!(recovered.coordinates.provider_revision, revision);
        assert_eq!(recovered.coordinates.inputs, INPUTS);
        assert_eq!(recovered.coordinates.responses, RESPONSES);
    }
    let mut alternate = EXPECTED;
    alternate.provider_revision[0] ^= 1;
    assert!(matches!(
        StudyMetadata::decode(&expected, header(), alternate),
        Err(StudyMetadataError::ProviderRevision)
    ));
    alternate = EXPECTED;
    alternate.responses = &RESPONSES[..1];
    let mut untouched = vec![0xa5; expected.len()];
    assert_eq!(
        alternate.encode_into(header(), &statistics, &mut untouched),
        Err(StudyMetadataError::Shape)
    );
    assert!(untouched.iter().all(|&value| value == 0xa5));

    let reversed_inputs = [INPUTS[1], INPUTS[0]];
    alternate = StudyCoordinates {
        inputs: &reversed_inputs,
        ..EXPECTED
    };
    assert!(matches!(
        StudyMetadata::decode(&expected, header(), alternate),
        Err(StudyMetadataError::Coordinate {
            response: false,
            column: 0,
            ..
        })
    ));

    let reversed_responses = [RESPONSES[1], RESPONSES[0]];
    alternate = StudyCoordinates {
        responses: &reversed_responses,
        ..EXPECTED
    };
    assert!(matches!(
        StudyMetadata::decode(&expected, header(), alternate),
        Err(StudyMetadataError::Coordinate {
            response: true,
            column: 0,
            ..
        })
    ));
}

#[test]
fn physical_archive_verifies_metadata_before_requesting_arrays() {
    let mut store = InMemoryStore::new();
    let prefix = ArtifactKey::borrowed("study/physical").expect("key");
    let valid = fixture_bytes(&statistical_payload());
    let mut wrong = valid.clone();
    wrong[12] ^= 1;

    let payload = StudyPayload {
        metadata: &valid,
        inputs: &[0; 16],
        responses: &[0; 16],
    };
    // 40-byte header, 186-byte statistics, four length-prefixed
    // descriptors of 53, 37, 44 and 46 bytes, then two 16-byte arrays.
    assert_eq!(valid.len(), 414);
    let limit = 446;
    {
        let mut archive = ConsusArchive::new(&mut store);
        assert!(matches!(
            archive.write_study_with_metadata(
                &prefix,
                header(),
                StudyPayload {
                    metadata: &wrong,
                    ..payload
                },
                EXPECTED
            ),
            Err(StudyArchiveError::Metadata(
                StudyMetadataError::ProviderRevision
            ))
        ));
        archive
            .write_study_with_metadata(&prefix, header(), payload, EXPECTED)
            .expect("valid write after rejected preflight");
        assert!(matches!(
            archive.read_study_with_metadata(&prefix, limit - 1, EXPECTED),
            Err(StudyArchiveError::PayloadLimitExceeded { limit: 445 })
        ));
        let record = archive
            .read_study_with_metadata(&prefix, limit, EXPECTED)
            .expect("read");
        assert_eq!(
            record
                .study_metadata(EXPECTED)
                .expect("verified")
                .coordinates
                .inputs,
            INPUTS
        );
        assert_eq!(record.inputs, payload.inputs);
        assert_eq!(record.responses, payload.responses);
    }
    store
        .delete("study/physical/inputs")
        .expect("remove numeric data");
    let archive = ConsusArchive::new(&mut store);
    assert!(matches!(
        archive.read_study_with_metadata(&prefix, limit - 1, EXPECTED),
        Err(StudyArchiveError::PayloadLimitExceeded { limit: 445 })
    ));
    let wrong_revision = StudyCoordinates {
        provider_revision: [1; 20],
        ..EXPECTED
    };
    assert!(matches!(
        archive.read_study_with_metadata(&prefix, limit, wrong_revision),
        Err(StudyArchiveError::Metadata(
            StudyMetadataError::ProviderRevision
        ))
    ));
    assert!(matches!(
        archive.read_study_with_metadata(&prefix, limit, EXPECTED),
        Err(StudyArchiveError::Provider(
            consus_core::Error::NotFound { .. }
        ))
    ));
}
