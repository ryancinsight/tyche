//! Consus adapter contracts.

use consus_zarr::InMemoryStore;
use tyche_consus::{ArtifactKey, ArtifactRead, ArtifactWrite, ConsusArchive};

#[test]
fn exact_byte_roundtrip_and_key_safety() {
    let mut store = InMemoryStore::new();
    let key = ArtifactKey::borrowed("studies/reference/responses/00000003").expect("valid");
    let payload = [0_u8, 1, 2, 127, 128, 255];
    let mut archive = ConsusArchive::new(&mut store);
    archive.write(&key, &payload).expect("write");
    assert_eq!(archive.read(&key).expect("read").as_ref(), payload);
    assert!(key.is_borrowed());
    for invalid in [
        "",
        "/absolute",
        r"C:\absolute",
        "study/../secret",
        "study//response",
        "./study",
        "scheme:key",
    ] {
        assert!(ArtifactKey::borrowed(invalid).is_err(), "{invalid:?}");
    }
}

#[test]
fn filesystem_reopen_preserves_replay_payload_and_missing_key_error() {
    use consus_zarr::FsStore;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock")
        .as_nanos();
    let root = std::env::temp_dir().join(format!("tyche-replay-{}-{nonce}", std::process::id()));
    fs::create_dir(&root).expect("unique test directory");
    let key = ArtifactKey::borrowed("study/replay").expect("valid");
    let missing = ArtifactKey::borrowed("study/missing").expect("valid");
    // Test-only payload: little-endian stream version 2, then seed
    // 0x54594348455f4c48. Not a production study schema.
    let payload = [
        2_u8, 0, 0, 0, 0x48, 0x4c, 0x5f, 0x45, 0x48, 0x43, 0x59, 0x54,
    ];
    {
        let mut store = FsStore::open(&root).expect("open writer");
        ConsusArchive::new(&mut store)
            .write(&key, &payload)
            .expect("write");
    }
    // Independent filesystem reader checks the provider's actual bytes.
    assert_eq!(
        fs::read(root.join("study").join("replay")).expect("bytes"),
        payload
    );
    {
        let mut store = FsStore::open(&root).expect("reopen reader");
        let archive = ConsusArchive::new(&mut store);
        assert_eq!(archive.read(&key).expect("read").as_ref(), payload);
        assert!(matches!(
            archive.read(&missing),
            Err(consus_core::Error::NotFound { .. })
        ));
    }
    fs::remove_dir_all(&root).expect("cleanup");
}

#[test]
fn study_schema_roundtrip_and_corruption() {
    use consus_zarr::Store;
    use core::num::NonZeroU64;
    use tyche_consus::{StudyArchiveError, StudyHeader, StudyPayload};
    use tyche_core::{Seed, SplitMix64};

    let prefix = ArtifactKey::borrowed("study/schema").expect("valid");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::new(2).expect("positive"),
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let input = [1.0_f64.to_le_bytes(), 2.0_f64.to_le_bytes()].concat();
    let response = [3.0_f64.to_le_bytes(), 6.0_f64.to_le_bytes()].concat();
    let payload = StudyPayload {
        metadata: b"model=x*3;unit=Pa",
        inputs: &input,
        responses: &response,
    };
    let mut store = InMemoryStore::new();
    {
        let mut archive = ConsusArchive::new(&mut store);
        archive
            .write_study(&prefix, header, payload)
            .expect("write");
        let record = archive.read_study(&prefix).expect("read");
        assert_eq!(record.header, header);
        assert_eq!(record.metadata.as_slice(), payload.metadata);
        assert_eq!(record.inputs, input);
        assert_eq!(record.responses, response);
        assert!(matches!(
            archive.write_study(&prefix, header, payload),
            Err(StudyArchiveError::NamespaceOccupied)
        ));
    }
    let manifest = store.get("study/schema/manifest").expect("manifest");
    // Independent Python struct.pack and zlib.crc32 reference, not the
    // production manifest encoder or Consus checksum implementation.
    let expected = [
        84, 89, 67, 72, 83, 84, 68, 89, 1, 0, 0, 0, 2, 0, 0, 0, 42, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0,
        0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 17, 0, 0, 0, 0, 0, 0, 0, 12,
        32, 5, 66, 95, 137, 163, 123, 111, 209, 57, 213, 201, 252, 114, 177,
    ];
    assert_eq!(manifest.as_slice(), expected.as_slice());
    assert_eq!(manifest.len(), 72);
    assert_eq!(&manifest[..8], b"TYCHSTDY");
    assert_eq!(&manifest[8..16], &[1, 0, 0, 0, 2, 0, 0, 0]);
    assert_eq!(&manifest[16..24], &42_u64.to_le_bytes());
    assert_eq!(&manifest[24..32], &2_u64.to_le_bytes());
    assert_eq!(&manifest[32..40], &1_u64.to_le_bytes());
    assert_eq!(&manifest[40..48], &1_u64.to_le_bytes());

    // Swap equal-sized arrays: length checks alone would accept this.
    store.set("study/schema/inputs", &response).expect("swap");
    assert!(matches!(
        ConsusArchive::new(&mut store).read_study(&prefix),
        Err(StudyArchiveError::ChecksumMismatch { artifact: "inputs" })
    ));
    store.set("study/schema/inputs", &input).expect("restore");
    let mut corrupted = response.clone();
    corrupted[0] ^= 1;
    store
        .set("study/schema/responses", &corrupted)
        .expect("corrupt");
    assert!(matches!(
        ConsusArchive::new(&mut store).read_study(&prefix),
        Err(StudyArchiveError::ChecksumMismatch {
            artifact: "responses"
        })
    ));
    store
        .set("study/schema/responses", &response)
        .expect("restore");
    let mut unknown = manifest.clone();
    unknown[8] = 99;
    store
        .set("study/schema/manifest", &unknown)
        .expect("version");
    assert!(matches!(
        ConsusArchive::new(&mut store).read_study(&prefix),
        Err(StudyArchiveError::UnsupportedVersion(99))
    ));
    let mut malformed = manifest.clone();
    malformed[16] ^= 1;
    store
        .set("study/schema/manifest", &malformed)
        .expect("corrupt header");
    assert!(matches!(
        ConsusArchive::new(&mut store).read_study(&prefix),
        Err(StudyArchiveError::ChecksumMismatch {
            artifact: "manifest"
        })
    ));

    let mut partial = InMemoryStore::new();
    partial.set("study/schema/inputs", &input).expect("partial");
    assert!(matches!(
        ConsusArchive::new(&mut partial).read_study(&prefix),
        Err(StudyArchiveError::Provider(
            consus_core::Error::NotFound { .. }
        ))
    ));
    assert!(matches!(
        ConsusArchive::new(&mut partial).write_study(&prefix, header, payload),
        Err(StudyArchiveError::NamespaceOccupied)
    ));
    partial
        .set("study/schema/manifest", &manifest)
        .expect("manifest");
    assert!(matches!(
        ConsusArchive::new(&mut partial).read_study(&prefix),
        Err(StudyArchiveError::Provider(
            consus_core::Error::NotFound { .. }
        ))
    ));
    let mut fresh = InMemoryStore::new();
    let wrong = StudyPayload {
        inputs: &input[..8],
        ..payload
    };
    assert!(matches!(
        ConsusArchive::new(&mut fresh).write_study(&prefix, header, wrong),
        Err(StudyArchiveError::InvalidLength { artifact: "inputs" })
    ));
    // A subsequent valid write proves that validation left no artifacts.
    ConsusArchive::new(&mut fresh)
        .write_study(&prefix, header, payload)
        .expect("fresh");
}
