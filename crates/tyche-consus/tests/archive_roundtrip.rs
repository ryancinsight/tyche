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
