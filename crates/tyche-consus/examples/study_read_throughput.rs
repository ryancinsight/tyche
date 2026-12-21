//! Compare legacy post-read validation with structured preflight recovery.

use consus_zarr::{InMemoryStore, Store};
use core::{
    hint::black_box,
    num::NonZeroU64,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};
use std::time::Instant;
use tyche_consus::{
    ArtifactKey, ConsusArchive, StudyArchiveError, StudyCovariance, StudyCovarianceKind,
    StudyHeader, StudyMarginal, StudyMarginals, StudyPayload, StudyProvenance, StudyRecord,
    StudyStatisticsError, StudyStatisticsSections,
};
use tyche_core::{Seed, SplitMix64};

#[derive(Default)]
struct Reads {
    calls: AtomicUsize,
    bytes: AtomicUsize,
}

impl Reads {
    fn take(&self) -> (usize, usize) {
        (self.calls.swap(0, Relaxed), self.bytes.swap(0, Relaxed))
    }
}

struct CountingStore<'a> {
    inner: InMemoryStore,
    reads: &'a Reads,
}

impl Store for CountingStore<'_> {
    fn get(&self, key: &str) -> consus_core::Result<Vec<u8>> {
        self.reads.calls.fetch_add(1, Relaxed);
        let bytes = self.inner.get(key)?;
        self.reads.bytes.fetch_add(bytes.len(), Relaxed);
        Ok(bytes)
    }

    fn set(&mut self, key: &str, value: &[u8]) -> consus_core::Result<()> {
        self.inner.set(key, value)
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

fn recover(
    archive: &ConsusArchive<'_, CountingStore<'_>>,
    prefix: &ArtifactKey<'_>,
    budget: usize,
    structured: bool,
) -> Result<StudyRecord, StudyArchiveError> {
    if structured {
        archive.read_study_statistics_with_limit(prefix, budget)
    } else {
        let record = archive.read_study_with_limit(prefix, budget)?;
        record
            .statistics_metadata()
            .map_err(StudyArchiveError::StatisticsMetadata)?;
        Ok(record)
    }
}

fn measure(
    archive: &ConsusArchive<'_, CountingStore<'_>>,
    reads: &Reads,
    prefix: &ArtifactKey<'_>,
    budget: usize,
    valid: bool,
    structured: bool,
) {
    let _ = reads.take();
    let check = || {
        let result = black_box(recover(archive, prefix, budget, structured));
        if valid {
            assert!(result.is_ok());
        } else {
            assert!(matches!(
                result,
                Err(StudyArchiveError::StatisticsMetadata(
                    StudyStatisticsError::UnsupportedVersion(2)
                ))
            ));
        }
    };
    check();
    let (calls, bytes) = reads.take();
    // 72-byte manifest, 150-byte envelope and two 524288-byte arrays.
    if !valid && structured {
        assert_eq!((calls, bytes), (2, 222));
    } else {
        assert_eq!((calls, bytes), (4, 1_048_798));
    }
    for _ in 0..8 {
        check();
    }
    let mut samples = [0; 9];
    for elapsed in &mut samples {
        let start = Instant::now();
        for _ in 0..32 {
            check();
        }
        *elapsed = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    println!(
        "valid={valid} structured={structured} gets={calls} returned_bytes={bytes} reads=32 ns_min={} ns_median={} ns_max={} samples={samples:?}",
        samples[0], samples[4], samples[8]
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let header = StudyHeader {
        stream: SplitMix64::VERSION,
        seed: Seed::new(42),
        rows: NonZeroU64::new(65_536).expect("positive"),
        input_columns: NonZeroU64::MIN,
        output_columns: NonZeroU64::MIN,
    };
    let provenance = StudyProvenance {
        model: "m",
        model_revision: "1",
        estimator: "e",
        estimator_revision: "2",
        source: "s",
        source_revision: "3",
    };
    let mut provenance_wire = [0; 42];
    provenance.encode_into(&mut provenance_wire)?;
    let mut covariance_wire = [0; 32];
    StudyCovariance::encode_into(
        StudyCovarianceKind::Model,
        header.input_columns,
        &[1.0],
        &mut covariance_wire,
    )?;
    let mut marginal_wire = [0; 40];
    StudyMarginals::encode_into(
        header.input_columns,
        &[StudyMarginal::Unspecified],
        &mut marginal_wire,
    )?;
    let sections = StudyStatisticsSections {
        provenance: &provenance_wire,
        covariance: &covariance_wire,
        marginals: &marginal_wire,
    };
    let mut metadata = [0; 150];
    sections.encode_into(header.input_columns, &mut metadata)?;
    let mut malformed = metadata;
    malformed[8] = 2;
    let array = vec![0; 524_288];
    let payload = StudyPayload {
        metadata: &metadata,
        inputs: &array,
        responses: &array,
    };
    let reads = Reads::default();
    let mut store = CountingStore {
        inner: InMemoryStore::new(),
        reads: &reads,
    };
    let mut archive = ConsusArchive::new(&mut store);
    let valid = ArtifactKey::borrowed("benchmark/valid")?;
    let invalid = ArtifactKey::borrowed("benchmark/invalid")?;
    archive.write_study_statistics(&valid, header, payload)?;
    archive.write_study(
        &invalid,
        header,
        StudyPayload {
            metadata: &malformed,
            ..payload
        },
    )?;
    let budget = 1_048_726;
    let legacy = recover(&archive, &valid, budget, false)?;
    let structured = recover(&archive, &valid, budget, true)?;
    assert_eq!(legacy, structured);
    assert_eq!(structured.header, header);
    assert_eq!(structured.metadata, metadata);
    assert_eq!(structured.inputs, array);
    assert_eq!(structured.responses, array);
    drop((legacy, structured));
    for (prefix, is_valid) in [(&valid, true), (&invalid, false)] {
        for preflight in [false, true] {
            measure(&archive, &reads, prefix, budget, is_valid, preflight);
        }
    }
    Ok(())
}
