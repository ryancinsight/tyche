//! Independent composition, framing and archive regressions.

use consus_zarr::InMemoryStore;
use core::num::NonZeroU64;
use tyche_consus::{
    ArtifactKey, ConsusArchive, StudyArchiveError, StudyCovarianceError, StudyCovarianceKind,
    StudyHeader, StudyMarginal, StudyPayload, StudyStatisticsError, StudyStatisticsMetadata,
    StudyStatisticsSections,
};
use tyche_core::{Seed, SplitMix64};

// Independent Python struct.pack oracle: <8sI header, then <Q + bytes
// for TYCHPROV (42 B), TYCHCOVR (48 B), TYCHDIST (60 B).
#[rustfmt::skip]
const WIRE: [u8; 186] = [
    84, 89, 67, 72, 83, 84, 65, 84, 1, 0, 0, 0, 42, 0, 0, 0, 0, 0, 0, 0,
    84, 89, 67, 72, 80, 82, 79, 86, 1, 0, 0, 0, 1, 0, 0, 0, 109, 1, 0, 0,
    0, 49, 1, 0, 0, 0, 101, 1, 0, 0, 0, 50, 1, 0, 0, 0, 115, 1, 0, 0,
    0, 51, 48, 0, 0, 0, 0, 0, 0, 0, 84, 89, 67, 72, 67, 79, 86, 82, 1, 0,
    0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    16, 64, 0, 0, 0, 0, 0, 0, 0, 192, 0, 0, 0, 0, 0, 0, 240, 63, 60, 0,
    0, 0, 0, 0, 0, 0, 84, 89, 67, 72, 68, 73, 83, 84, 1, 0, 0, 0, 2, 0,
    0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 64, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 240, 63, 0, 0,
    0, 0, 0, 0, 240, 63,
];

fn width() -> NonZeroU64 {
    NonZeroU64::new(2).expect("positive")
}

fn sections() -> StudyStatisticsSections<'static> {
    StudyStatisticsSections {
        provenance: &WIRE[20..62],
        covariance: &WIRE[70..118],
        marginals: &WIRE[126..],
    }
}

#[test]
fn statistical_envelope_matches_independent_wire() {
    let mut encoded = [0; 186];
    assert_eq!(sections().encoded_len(), Ok(WIRE.len()));
    sections()
        .encode_into(width(), &mut encoded)
        .expect("encode");
    assert_eq!(encoded, WIRE);
    let view = StudyStatisticsMetadata::decode(&encoded, width()).expect("decode");
    assert_eq!(view.provenance.model, "m");
    assert_eq!(view.provenance.source_revision, "3");
    assert_eq!(view.covariance.kind(), StudyCovarianceKind::Model);
    assert_eq!(view.covariance.entry(0, 1), Some(-2.0));
    assert_eq!(view.covariance.entry(1, 1), Some(1.0));
    assert_eq!(
        view.marginals.entry(0),
        Some(StudyMarginal::Normal {
            mean: 0.0,
            standard_deviation: 2.0,
        })
    );
    assert_eq!(view.provenance.model.as_ptr(), encoded[36..].as_ptr());
}

#[test]
fn statistical_envelope_rejects_invalid_framing_and_width() {
    for n in 0..WIRE.len() {
        assert!(StudyStatisticsMetadata::decode(&WIRE[..n], width()).is_err());
    }
    let mut extra = WIRE.to_vec();
    extra.push(0);
    assert!(matches!(
        StudyStatisticsMetadata::decode(&extra, width()),
        Err(StudyStatisticsError::InvalidFormat)
    ));
    let mut malformed = WIRE;
    malformed[8] = 2;
    assert!(matches!(
        StudyStatisticsMetadata::decode(&malformed, width()),
        Err(StudyStatisticsError::UnsupportedVersion(2))
    ));
    malformed = WIRE;
    malformed[12..20].fill(255);
    assert!(StudyStatisticsMetadata::decode(&malformed, width()).is_err());
    assert!(matches!(
        StudyStatisticsMetadata::decode(&WIRE, NonZeroU64::MIN),
        Err(StudyStatisticsError::Covariance(
            StudyCovarianceError::WidthMismatch
        ))
    ));
    let mut wrong = sections();
    wrong.covariance = sections().marginals;
    wrong.marginals = sections().covariance;
    let mut output = [0x5a; 186];
    assert!(matches!(
        wrong.encode_into(width(), &mut output),
        Err(StudyStatisticsError::Covariance(_))
    ));
    assert_eq!(output, [0x5a; 186]);
    assert_eq!(
        sections().encode_into(width(), &mut output[..185]),
        Err(StudyStatisticsError::BufferLength)
    );
    assert_eq!(output, [0x5a; 186]);
}

#[test]
fn statistical_archive_preflight_and_recovery() {
    let mut store = InMemoryStore::new();
    let mut archive = ConsusArchive::new(&mut store);
    let prefix = ArtifactKey::borrowed("study/statistics").expect("key");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: width(),
        output_columns: NonZeroU64::MIN,
    };
    let inputs = [0.0_f64, 1.0].map(f64::to_le_bytes).concat();
    let responses = 2.0_f64.to_le_bytes();
    let mut malformed = WIRE;
    malformed[8] = 2;
    let payload = StudyPayload {
        metadata: &malformed,
        inputs: &inputs,
        responses: &responses,
    };
    assert!(matches!(
        archive.write_study_statistics(&prefix, header, payload),
        Err(StudyArchiveError::StatisticsMetadata(_))
    ));
    archive
        .write_study_statistics(
            &prefix,
            header,
            StudyPayload {
                metadata: &WIRE,
                ..payload
            },
        )
        .expect("fresh namespace");
    let record = archive.read_study_with_limit(&prefix, 210).expect("read");
    assert_eq!(record.header, header);
    assert_eq!(record.metadata, WIRE);
    assert_eq!(record.inputs, inputs);
    assert_eq!(record.responses, responses);
    assert_eq!(
        record
            .statistics_metadata()
            .expect("decode")
            .covariance
            .entry(1, 0),
        Some(-2.0)
    );
    // Opaque legacy writes remain byte-preserving, but CRC validity alone
    // must not imply that an unknown statistical schema can be interpreted.
    let legacy = ArtifactKey::borrowed("study/legacy").expect("key");
    archive
        .write_study(&legacy, header, payload)
        .expect("legacy write");
    let legacy_record = archive.read_study(&legacy).expect("legacy read");
    assert_eq!(legacy_record.metadata, malformed);
    assert!(matches!(
        legacy_record.statistics_metadata(),
        Err(StudyStatisticsError::UnsupportedVersion(2))
    ));
}

/// CRC-valid but unsupported metadata must be rejected before requesting arrays.
#[test]
fn structured_read_validates_metadata_before_arrays() {
    use consus_zarr::Store;

    let prefix = ArtifactKey::borrowed("study/preflight").expect("key");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: width(),
        output_columns: NonZeroU64::MIN,
    };
    let inputs = [0.0_f64, 1.0].map(f64::to_le_bytes).concat();
    let responses = 2.0_f64.to_le_bytes();
    let mut store = InMemoryStore::new();
    let payload = StudyPayload {
        metadata: &WIRE,
        inputs: &inputs,
        responses: &responses,
    };
    let mut malformed = WIRE;
    malformed[8] = 2;
    {
        let mut archive = ConsusArchive::new(&mut store);
        archive
            .write_study_statistics(&prefix, header, payload)
            .expect("valid write");
        // 186 metadata + 16 input + 8 response bytes.
        let record = archive
            .read_study_statistics_with_limit(&prefix, 210)
            .expect("valid read");
        assert_eq!(record.metadata, WIRE);
        assert_eq!(record.inputs, inputs);
        assert_eq!(record.responses, responses);
        assert!(matches!(
            archive.read_study_statistics_with_limit(&prefix, 209),
            Err(StudyArchiveError::PayloadLimitExceeded { limit: 209 })
        ));
        let invalid = ArtifactKey::borrowed("study/invalid").expect("key");
        archive
            .write_study(
                &invalid,
                header,
                StudyPayload {
                    metadata: &malformed,
                    ..payload
                },
            )
            .expect("legacy write");
    }
    store.delete("study/invalid/inputs").expect("remove inputs");
    let invalid = ArtifactKey::borrowed("study/invalid").expect("key");
    let archive = ConsusArchive::new(&mut store);
    assert!(matches!(
        archive.read_study_statistics_with_limit(&invalid, 210),
        Err(StudyArchiveError::StatisticsMetadata(
            StudyStatisticsError::UnsupportedVersion(2)
        ))
    ));
    assert!(matches!(
        archive.read_study_with_limit(&invalid, 210),
        Err(StudyArchiveError::Provider(
            consus_core::Error::NotFound { .. }
        ))
    ));
}
