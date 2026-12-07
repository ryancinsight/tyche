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

fn reject_corrupt_study_payloads(
    store: &mut InMemoryStore,
    prefix: &ArtifactKey<'_>,
    input: &[u8],
    response: &[u8],
    manifest: &[u8],
) {
    use consus_zarr::Store;
    use tyche_consus::StudyArchiveError;

    // Swap equal-sized arrays: length checks alone would accept this.
    store.set("study/schema/inputs", response).expect("swap");
    assert!(matches!(
        ConsusArchive::new(store).read_study(prefix),
        Err(StudyArchiveError::ChecksumMismatch { artifact: "inputs" })
    ));
    store.set("study/schema/inputs", input).expect("restore");
    let mut corrupted = response.to_vec();
    corrupted[0] ^= 1;
    store
        .set("study/schema/responses", &corrupted)
        .expect("corrupt");
    assert!(matches!(
        ConsusArchive::new(store).read_study(prefix),
        Err(StudyArchiveError::ChecksumMismatch {
            artifact: "responses"
        })
    ));
    store
        .set("study/schema/responses", response)
        .expect("restore");
    let mut unknown = manifest.to_vec();
    unknown[8] = 99;
    store
        .set("study/schema/manifest", &unknown)
        .expect("version");
    assert!(matches!(
        ConsusArchive::new(store).read_study(prefix),
        Err(StudyArchiveError::UnsupportedVersion(99))
    ));
    let mut malformed = manifest.to_vec();
    malformed[16] ^= 1;
    store
        .set("study/schema/manifest", &malformed)
        .expect("corrupt header");
    assert!(matches!(
        ConsusArchive::new(store).read_study(prefix),
        Err(StudyArchiveError::ChecksumMismatch {
            artifact: "manifest"
        })
    ));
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

    reject_corrupt_study_payloads(&mut store, &prefix, &input, &response, &manifest);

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

#[test]
fn interrupted_study_writes_never_expose_a_complete_manifest() {
    use consus_zarr::Store;
    use core::num::NonZeroU64;
    use tyche_consus::{StudyArchiveError, StudyHeader, StudyPayload};
    use tyche_core::{Seed, SplitMix64};

    struct Interrupted {
        inner: InMemoryStore,
        remaining: usize,
        written: Vec<String>,
    }

    impl Store for Interrupted {
        fn get(&self, key: &str) -> consus_core::Result<Vec<u8>> {
            self.inner.get(key)
        }

        fn set(&mut self, key: &str, value: &[u8]) -> consus_core::Result<()> {
            if self.remaining == 0 {
                // Inject an actual provider error before any write.
                return self.inner.get("never-created").map(|_| ());
            }
            self.inner.set(key, value)?;
            self.remaining -= 1;
            self.written.push(key.to_owned());
            Ok(())
        }

        fn delete(&mut self, key: &str) -> consus_core::Result<()> {
            self.inner.delete(key)
        }

        fn list(&self, prefix: &str) -> consus_core::Result<Vec<String>> {
            self.inner.list(prefix)
        }

        fn contains(&self, key: &str) -> consus_core::Result<bool> {
            self.inner.contains(key)
        }
    }

    let prefix = ArtifactKey::borrowed("study/interrupted").expect("valid");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::MIN,
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let input = 1.0_f64.to_le_bytes();
    let response = 3.0_f64.to_le_bytes();
    let payload = StudyPayload {
        metadata: b"model=x*3",
        inputs: &input,
        responses: &response,
    };
    let order = [
        "study/interrupted/metadata",
        "study/interrupted/inputs",
        "study/interrupted/responses",
        "study/interrupted/manifest",
    ];
    for successful in 0..=4 {
        let mut store = Interrupted {
            inner: InMemoryStore::new(),
            remaining: successful,
            written: Vec::new(),
        };
        let result = ConsusArchive::new(&mut store).write_study(&prefix, header, payload);
        assert_eq!(store.written, order[..successful]);
        if successful == 4 {
            result.expect("all writes completed");
            let record = ConsusArchive::new(&mut store)
                .read_study(&prefix)
                .expect("complete");
            assert_eq!(record.responses, response);
        } else {
            assert!(matches!(result, Err(StudyArchiveError::Provider(_))));
            assert!(!store.contains(order[3]).expect("lookup"));
            assert!(matches!(
                ConsusArchive::new(&mut store).read_study(&prefix),
                Err(StudyArchiveError::Provider(
                    consus_core::Error::NotFound { .. }
                ))
            ));
            if successful > 0 {
                store.remaining = 4;
                assert!(matches!(
                    ConsusArchive::new(&mut store).write_study(&prefix, header, payload),
                    Err(StudyArchiveError::NamespaceOccupied)
                ));
                assert_eq!(store.written, order[..successful]);
            }
        }
    }
}

#[test]
fn independent_reader_rejects_inconsistent_archive() {
    use consus_zarr::FsStore;
    use core::num::NonZeroU64;
    use std::{
        fs,
        time::{SystemTime, UNIX_EPOCH},
    };
    use tyche_consus::{StudyArchiveError, StudyHeader, StudyPayload};
    use tyche_core::{Seed, SplitMix64};

    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock")
        .as_nanos();
    let root = std::env::temp_dir().join(format!("tyche-schema-{}-{nonce}", std::process::id()));
    fs::create_dir(&root).expect("unique directory");
    let prefix = ArtifactKey::borrowed("study/schema").expect("valid");
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::new(2).expect("positive"),
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let input = [1.0_f64.to_le_bytes(), 2.0_f64.to_le_bytes()].concat();
    let responses = [3.0_f64.to_le_bytes(), 6.0_f64.to_le_bytes()].concat();
    {
        let mut store = FsStore::open(&root).expect("open writer");
        ConsusArchive::new(&mut store)
            .write_study(
                &prefix,
                header,
                StudyPayload {
                    metadata: b"model=x*3;unit=Pa",
                    inputs: &input,
                    responses: &responses,
                },
            )
            .expect("write");
    }
    // Read the physical files without the ConsusArchive parser.
    let dir = root.join("study").join("schema");
    let manifest = fs::read(dir.join("manifest")).expect("manifest");
    assert_eq!(&manifest[..8], b"TYCHSTDY");
    assert_eq!(manifest.len(), 72);
    assert_eq!(&manifest[8..16], &[1, 0, 0, 0, 2, 0, 0, 0]);
    assert_eq!(&manifest[68..72], &0xb172_fcc9_u32.to_le_bytes());
    assert_eq!(
        fs::read(dir.join("metadata")).expect("metadata"),
        b"model=x*3;unit=Pa"
    );
    assert_eq!(fs::read(dir.join("inputs")).expect("inputs"), input);
    assert_eq!(
        fs::read(dir.join("responses")).expect("responses"),
        responses
    );
    {
        let mut store = FsStore::open(&root).expect("reopen");
        let record = ConsusArchive::new(&mut store)
            .read_study(&prefix)
            .expect("recover");
        assert_eq!(record.header, header);
        assert_eq!(record.responses, responses);
    }
    fs::write(dir.join("responses"), &input).expect("swap");
    {
        let mut store = FsStore::open(&root).expect("reopen corrupted archive");
        assert!(matches!(
            ConsusArchive::new(&mut store).read_study(&prefix),
            Err(StudyArchiveError::ChecksumMismatch {
                artifact: "responses"
            })
        ));
    }
    fs::remove_dir_all(&root).expect("cleanup");
}

#[test]
fn declared_study_budget_precedes_payload_requests() {
    use consus_zarr::Store;
    use core::num::NonZeroU64;
    use tyche_consus::{StudyArchiveError, StudyHeader, StudyPayload};
    use tyche_core::{Seed, SplitMix64};

    let prefix = ArtifactKey::borrowed("study/budget").expect("valid");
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
    {
        let mut archive = ConsusArchive::new(&mut store);
        archive
            .write_study(
                &prefix,
                header,
                StudyPayload {
                    metadata: b"model=x*3;unit=Pa",
                    inputs: &inputs,
                    responses: &responses,
                },
            )
            .expect("write");
        // Independent byte count: 17 + 2*8 + 2*8 = 49.
        let record = archive.read_study_with_limit(&prefix, 49).expect("fits");
        assert_eq!(record.inputs, inputs);
        assert_eq!(record.responses, responses);
        assert!(matches!(
            archive.read_study_with_limit(&prefix, 48),
            Err(StudyArchiveError::PayloadLimitExceeded { limit: 48 })
        ));
    }
    // A missing first payload must not mask a manifest-only limit failure.
    // With an adequate budget, the same archive instead reports NotFound.
    store.delete("study/budget/metadata").expect("delete");
    let archive = ConsusArchive::new(&mut store);
    assert!(matches!(
        archive.read_study_with_limit(&prefix, 48),
        Err(StudyArchiveError::PayloadLimitExceeded { limit: 48 })
    ));
    assert!(matches!(
        archive.read_study_with_limit(&prefix, 49),
        Err(StudyArchiveError::Provider(
            consus_core::Error::NotFound { .. }
        ))
    ));
}
