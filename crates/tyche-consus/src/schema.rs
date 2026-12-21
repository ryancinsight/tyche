//! Versioned binary64 study archive with manifest-last logical completeness.

use consus_compression::Crc32;
use consus_zarr::Store;
use core::{fmt, num::NonZeroU64};
use tyche_core::{Seed, StreamVersion};

use crate::{
    ArtifactKey, ArtifactKeyError, ArtifactRead, ArtifactWrite, ConsusArchive, StudyCoordinates,
    StudyMetadata, StudyMetadataError, StudyStatisticsError, StudyStatisticsMetadata,
};

const MAGIC: &[u8; 8] = b"TYCHSTDY";
const VERSION: u32 = 1;
const MANIFEST_BYTES: usize = 72;

/// Shape and replay identity of a row-major binary64 study.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StudyHeader {
    /// Counter stream version, preserved even if unsupported by this reader.
    pub stream: StreamVersion,
    /// Original study seed.
    pub seed: Seed,
    /// Number of paired input/output rows.
    pub rows: NonZeroU64,
    /// Number of input coordinates per row.
    pub input_columns: NonZeroU64,
    /// Number of response coordinates per row.
    pub output_columns: NonZeroU64,
}

/// Caller-owned archive payloads. Numeric arrays contain little-endian f64 bits.
#[derive(Debug, Clone, Copy)]
pub struct StudyPayload<'a> {
    /// Opaque metadata bytes (units, model and design provenance are caller-owned).
    pub metadata: &'a [u8],
    /// Row-major input array.
    pub inputs: &'a [u8],
    /// Row-major response array.
    pub responses: &'a [u8],
}

/// Validated, owned study archive. Numeric bytes preserve all bit patterns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StudyRecord {
    /// Recorded shape and replay identity.
    pub header: StudyHeader,
    /// Original metadata bytes.
    pub metadata: Vec<u8>,
    /// Original row-major input bytes.
    pub inputs: Vec<u8>,
    /// Original row-major response bytes.
    pub responses: Vec<u8>,
}

/// Failure to write or recover a complete study.
#[derive(Debug)]
#[non_exhaustive]
pub enum StudyArchiveError {
    /// Derived artifact key is invalid.
    Key(ArtifactKeyError),
    /// The storage provider failed, including a missing required artifact.
    Provider(consus_core::Error),
    /// The namespace is not fresh; overwriting or retrying partial writes is forbidden.
    NamespaceOccupied,
    /// The manifest magic, size or stream identifier is invalid.
    InvalidManifest,
    /// The schema version is not supported.
    UnsupportedVersion(u32),
    /// Array shape or byte length cannot be represented or does not match.
    InvalidLength {
        /// Artifact whose length is invalid.
        artifact: &'static str,
    },
    /// The manifest declares more payload bytes than the caller permits.
    PayloadLimitExceeded {
        /// Maximum permitted total metadata, input and response bytes.
        limit: usize,
    },
    /// Statistical metadata failed validation during a structured read or write.
    StatisticsMetadata(StudyStatisticsError),
    /// Complete study metadata failed its statistical or physical validation.
    Metadata(StudyMetadataError),
    /// A stored checksum does not match the recovered bytes.
    ChecksumMismatch {
        /// Artifact whose checksum failed.
        artifact: &'static str,
    },
}

impl fmt::Display for StudyArchiveError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Key(error) => fmt::Display::fmt(error, formatter),
            Self::Provider(error) => fmt::Display::fmt(error, formatter),
            Self::NamespaceOccupied => formatter.write_str("study namespace is not fresh"),
            Self::InvalidManifest => formatter.write_str("invalid study manifest"),
            Self::UnsupportedVersion(version) => {
                write!(formatter, "unsupported study schema {version}")
            }
            Self::InvalidLength { artifact } => write!(formatter, "invalid length for {artifact}"),
            Self::PayloadLimitExceeded { limit } => {
                write!(formatter, "declared study payload exceeds {limit} bytes")
            }
            Self::StatisticsMetadata(error) => fmt::Display::fmt(error, formatter),
            Self::Metadata(error) => fmt::Display::fmt(error, formatter),
            Self::ChecksumMismatch { artifact } => {
                write!(formatter, "checksum mismatch for {artifact}")
            }
        }
    }
}

impl core::error::Error for StudyArchiveError {}

impl From<consus_core::Error> for StudyArchiveError {
    fn from(error: consus_core::Error) -> Self {
        Self::Provider(error)
    }
}

impl From<ArtifactKeyError> for StudyArchiveError {
    fn from(error: ArtifactKeyError) -> Self {
        Self::Key(error)
    }
}

fn keys(prefix: &ArtifactKey<'_>) -> Result<[ArtifactKey<'static>; 4], StudyArchiveError> {
    let root = prefix.as_str();
    Ok([
        ArtifactKey::owned(format!("{root}/metadata"))?,
        ArtifactKey::owned(format!("{root}/inputs"))?,
        ArtifactKey::owned(format!("{root}/responses"))?,
        ArtifactKey::owned(format!("{root}/manifest"))?,
    ])
}

fn array_length(
    rows: NonZeroU64,
    columns: NonZeroU64,
    artifact: &'static str,
) -> Result<usize, StudyArchiveError> {
    rows.get()
        .checked_mul(columns.get())
        .and_then(|count| count.checked_mul(8))
        .and_then(|bytes| usize::try_from(bytes).ok())
        .ok_or(StudyArchiveError::InvalidLength { artifact })
}

fn check_length(
    actual: usize,
    expected: usize,
    artifact: &'static str,
) -> Result<(), StudyArchiveError> {
    if actual == expected {
        Ok(())
    } else {
        Err(StudyArchiveError::InvalidLength { artifact })
    }
}

fn word_at(bytes: &[u8; MANIFEST_BYTES], start: usize) -> u32 {
    u32::from_le_bytes(
        bytes[start..start + 4]
            .try_into()
            .expect("fixed manifest field"),
    )
}

fn double_word_at(bytes: &[u8; MANIFEST_BYTES], start: usize) -> u64 {
    u64::from_le_bytes(
        bytes[start..start + 8]
            .try_into()
            .expect("fixed manifest field"),
    )
}

fn verify_crc(
    bytes: &[u8],
    expected: u32,
    artifact: &'static str,
) -> Result<(), StudyArchiveError> {
    if Crc32::compute_slice(bytes) == expected {
        Ok(())
    } else {
        Err(StudyArchiveError::ChecksumMismatch { artifact })
    }
}

fn encode_manifest(
    header: StudyHeader,
    payload: StudyPayload<'_>,
) -> Result<[u8; MANIFEST_BYTES], StudyArchiveError> {
    check_length(
        payload.inputs.len(),
        array_length(header.rows, header.input_columns, "inputs")?,
        "inputs",
    )?;
    check_length(
        payload.responses.len(),
        array_length(header.rows, header.output_columns, "responses")?,
        "responses",
    )?;
    let metadata_len =
        u64::try_from(payload.metadata.len()).map_err(|_| StudyArchiveError::InvalidLength {
            artifact: "metadata",
        })?;
    let mut bytes = [0; MANIFEST_BYTES];
    bytes[..8].copy_from_slice(MAGIC);
    bytes[8..12].copy_from_slice(&VERSION.to_le_bytes());
    bytes[12..16].copy_from_slice(&header.stream.get().to_le_bytes());
    bytes[16..24].copy_from_slice(&header.seed.bits().to_le_bytes());
    bytes[24..32].copy_from_slice(&header.rows.get().to_le_bytes());
    bytes[32..40].copy_from_slice(&header.input_columns.get().to_le_bytes());
    bytes[40..48].copy_from_slice(&header.output_columns.get().to_le_bytes());
    bytes[48..56].copy_from_slice(&metadata_len.to_le_bytes());
    bytes[56..60].copy_from_slice(&Crc32::compute_slice(payload.metadata).to_le_bytes());
    bytes[60..64].copy_from_slice(&Crc32::compute_slice(payload.inputs).to_le_bytes());
    bytes[64..68].copy_from_slice(&Crc32::compute_slice(payload.responses).to_le_bytes());
    let checksum = Crc32::compute_slice(&bytes[..68]);
    bytes[68..].copy_from_slice(&checksum.to_le_bytes());
    Ok(bytes)
}

/// Declared length and CRC of one payload artifact.
#[derive(Clone, Copy)]
struct Expected {
    len: usize,
    crc: u32,
}

impl Expected {
    fn verify(self, bytes: &[u8], artifact: &'static str) -> Result<(), StudyArchiveError> {
        check_length(bytes.len(), self.len, artifact)?;
        verify_crc(bytes, self.crc, artifact)
    }
}

/// A checksum-validated manifest whose declared payload fits the caller budget.
///
/// Decoding is independent of the store type, so it is compiled once rather
/// than once per `ConsusArchive<S>` instantiation.
struct DecodedManifest {
    header: StudyHeader,
    metadata: Expected,
    inputs: Expected,
    responses: Expected,
}

impl DecodedManifest {
    fn decode(manifest: &[u8], max_payload_bytes: usize) -> Result<Self, StudyArchiveError> {
        let bytes: &[u8; MANIFEST_BYTES] = manifest
            .try_into()
            .map_err(|_| StudyArchiveError::InvalidManifest)?;
        if &bytes[..8] != MAGIC {
            return Err(StudyArchiveError::InvalidManifest);
        }
        let version = word_at(bytes, 8);
        if version != VERSION {
            return Err(StudyArchiveError::UnsupportedVersion(version));
        }
        verify_crc(&bytes[..68], word_at(bytes, 68), "manifest")?;
        let header = StudyHeader {
            stream: StreamVersion::new(word_at(bytes, 12))
                .ok_or(StudyArchiveError::InvalidManifest)?,
            seed: Seed::new(double_word_at(bytes, 16)),
            rows: NonZeroU64::new(double_word_at(bytes, 24))
                .ok_or(StudyArchiveError::InvalidManifest)?,
            input_columns: NonZeroU64::new(double_word_at(bytes, 32))
                .ok_or(StudyArchiveError::InvalidManifest)?,
            output_columns: NonZeroU64::new(double_word_at(bytes, 40))
                .ok_or(StudyArchiveError::InvalidManifest)?,
        };
        let metadata_len = usize::try_from(double_word_at(bytes, 48)).map_err(|_| {
            StudyArchiveError::InvalidLength {
                artifact: "metadata",
            }
        })?;
        let input_len = array_length(header.rows, header.input_columns, "inputs")?;
        let response_len = array_length(header.rows, header.output_columns, "responses")?;
        let declared = metadata_len
            .checked_add(input_len)
            .and_then(|bytes| bytes.checked_add(response_len))
            .ok_or(StudyArchiveError::PayloadLimitExceeded {
                limit: max_payload_bytes,
            })?;
        if declared > max_payload_bytes {
            return Err(StudyArchiveError::PayloadLimitExceeded {
                limit: max_payload_bytes,
            });
        }
        Ok(Self {
            header,
            metadata: Expected {
                len: metadata_len,
                crc: word_at(bytes, 56),
            },
            inputs: Expected {
                len: input_len,
                crc: word_at(bytes, 60),
            },
            responses: Expected {
                len: response_len,
                crc: word_at(bytes, 64),
            },
        })
    }
}

/// Metadata validation applied between the metadata CRC and the array reads.
///
/// A value rather than a closure keeps `read_study_impl` to one
/// instantiation per store type instead of one per public reader.
#[derive(Clone, Copy)]
enum MetadataCheck<'a> {
    /// Legacy opaque bytes: length and CRC only.
    Opaque,
    /// TYCHSTAT statistical envelope.
    Statistics,
    /// TYCHMETA envelope against the expected physical schema.
    Physical(StudyCoordinates<'a>),
}

impl MetadataCheck<'_> {
    fn apply(self, metadata: &[u8], header: StudyHeader) -> Result<(), StudyArchiveError> {
        match self {
            Self::Opaque => Ok(()),
            Self::Statistics => StudyStatisticsMetadata::decode(metadata, header.input_columns)
                .map(|_| ())
                .map_err(StudyArchiveError::StatisticsMetadata),
            Self::Physical(expected) => StudyMetadata::decode(metadata, header, expected)
                .map(|_| ())
                .map_err(StudyArchiveError::Metadata),
        }
    }
}

impl<S: Store> ConsusArchive<'_, S> {
    /// Write a complete study to a fresh, exclusively owned namespace.
    ///
    /// Shape and key validation precede all writes. Existing artifacts, even
    /// from an incomplete write, are rejected. The manifest is written last.
    /// The caller must ensure exclusive access to this namespace; read-before-
    /// write is not a transactional compare-and-set. CRC-32 detects accidental
    /// corruption, not malicious modification. No crash durability is claimed.
    ///
    /// # Errors
    /// Returns typed validation, occupied-namespace or provider failures.
    /// A provider failure may leave an incomplete namespace.
    pub fn write_study(
        &mut self,
        prefix: &ArtifactKey<'_>,
        header: StudyHeader,
        payload: StudyPayload<'_>,
    ) -> Result<(), StudyArchiveError> {
        let manifest = encode_manifest(header, payload)?;
        let keys = keys(prefix)?;
        for key in &keys {
            if self.contains(key)? {
                return Err(StudyArchiveError::NamespaceOccupied);
            }
        }
        for (key, bytes) in keys.iter().zip([
            payload.metadata,
            payload.inputs,
            payload.responses,
            manifest.as_slice(),
        ]) {
            self.write(key, bytes)?;
        }
        Ok(())
    }

    /// Write a statistical study after validating its metadata envelope.
    ///
    /// The generic opaque-metadata writer remains available for legacy
    /// records. Neither path claims unit identity or crash durability.
    ///
    /// # Errors
    /// Rejects invalid statistical metadata before any storage operation,
    /// then applies the same checks as [`Self::write_study`].
    pub fn write_study_statistics(
        &mut self,
        prefix: &ArtifactKey<'_>,
        header: StudyHeader,
        payload: StudyPayload<'_>,
    ) -> Result<(), StudyArchiveError> {
        StudyStatisticsMetadata::decode(payload.metadata, header.input_columns)
            .map_err(StudyArchiveError::StatisticsMetadata)?;
        self.write_study(prefix, header, payload)
    }

    /// Recover and validate a complete study, without executing its model.
    ///
    /// Reads the manifest first, checks its version, shape and CRC, then
    /// validates each payload's byte length and position-specific CRC.
    /// Storage is owned once by the provider's returned vectors. The reader
    /// preserves unknown nonzero stream versions and metadata bytes but does
    /// not claim that they are executable by this version of Tyche.
    ///
    /// # Errors
    /// Rejects absent, malformed, unsupported or mismatched artifacts.
    pub fn read_study(&self, prefix: &ArtifactKey<'_>) -> Result<StudyRecord, StudyArchiveError> {
        self.read_study_with_limit(prefix, usize::MAX)
    }

    /// Recover a study only if its declared total payload fits a byte budget.
    ///
    /// The checksum-validated manifest is read first. Checked addition of
    /// metadata, input and response lengths precedes every payload request.
    /// The budget excludes the fixed manifest and storage-provider overhead.
    /// It limits declared sizes, not actual provider allocations: a provider
    /// returning bytes larger than the manifest can still allocate them before
    /// the reader rejects the length mismatch. It is not a hostile-store
    /// memory bound.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::read_study`] and
    /// [`StudyArchiveError::PayloadLimitExceeded`] if the total exceeds the
    /// budget or cannot be represented by usize.
    pub fn read_study_with_limit(
        &self,
        prefix: &ArtifactKey<'_>,
        max_payload_bytes: usize,
    ) -> Result<StudyRecord, StudyArchiveError> {
        self.read_study_impl(prefix, max_payload_bytes, MetadataCheck::Opaque)
    }

    /// Recover a statistical study, rejecting invalid metadata before reading arrays.
    ///
    /// Applies the same declared byte budget and CRC checks as
    /// [`Self::read_study_with_limit`]. The statistical envelope is validated
    /// after its length and checksum, but before requesting either numeric
    /// payload. Opaque legacy metadata is not accepted by this method.
    /// This does not establish unit identity, PSD or crash durability.
    ///
    /// # Errors
    /// Returns the ordinary archive errors or
    /// [`StudyArchiveError::StatisticsMetadata`] for an invalid envelope.
    pub fn read_study_statistics_with_limit(
        &self,
        prefix: &ArtifactKey<'_>,
        max_payload_bytes: usize,
    ) -> Result<StudyRecord, StudyArchiveError> {
        self.read_study_impl(prefix, max_payload_bytes, MetadataCheck::Statistics)
    }

    /// Recover a study after validating the expected physical schema and statistics.
    ///
    /// Aequitas checks each column after metadata length and CRC validation.
    /// This occurs before either numeric payload is requested.
    ///
    /// # Errors
    /// Returns archive or metadata errors, including a different provider revision
    /// or a descriptor that does not match its expected column.
    pub fn read_study_with_metadata(
        &self,
        prefix: &ArtifactKey<'_>,
        max_payload_bytes: usize,
        expected: StudyCoordinates<'_>,
    ) -> Result<StudyRecord, StudyArchiveError> {
        self.read_study_impl(prefix, max_payload_bytes, MetadataCheck::Physical(expected))
    }

    fn read_study_impl(
        &self,
        prefix: &ArtifactKey<'_>,
        max_payload_bytes: usize,
        check: MetadataCheck<'_>,
    ) -> Result<StudyRecord, StudyArchiveError> {
        let [metadata_key, input_key, response_key, manifest_key] = keys(prefix)?;
        let manifest = DecodedManifest::decode(&self.read(&manifest_key)?, max_payload_bytes)?;
        let header = manifest.header;
        let metadata = self.read(&metadata_key)?;
        manifest.metadata.verify(&metadata, "metadata")?;
        check.apply(&metadata, header)?;
        let inputs = self.read(&input_key)?;
        manifest.inputs.verify(&inputs, "inputs")?;
        let responses = self.read(&response_key)?;
        manifest.responses.verify(&responses, "responses")?;
        Ok(StudyRecord {
            header,
            metadata,
            inputs,
            responses,
        })
    }
}
