//! Composed statistical metadata; physical unit identity remains provider-owned.

use core::{fmt, num::NonZeroU64};

use crate::{
    StudyCovariance, StudyCovarianceError, StudyMarginalError, StudyMarginals, StudyProvenance,
    StudyProvenanceError, StudyRecord,
};

const MAGIC: &[u8; 8] = b"TYCHSTAT";
const VERSION: u32 = 1;
const OVERHEAD: usize = 36;

/// Invalid framing or a rejected nested statistical record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyStatisticsError {
    /// Incorrect magic, truncated record or trailing bytes.
    InvalidFormat,
    /// Unsupported envelope version.
    UnsupportedVersion(u32),
    /// Encoded length exceeds the addressable range.
    Length,
    /// Destination length differs from the exact wire length.
    BufferLength,
    /// Invalid provenance section.
    Provenance(StudyProvenanceError),
    /// Invalid covariance section or input width.
    Covariance(StudyCovarianceError),
    /// Invalid marginal section or input width.
    Marginals(StudyMarginalError),
}

impl fmt::Display for StudyStatisticsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFormat => f.write_str("invalid statistical metadata framing"),
            Self::UnsupportedVersion(version) => {
                write!(f, "unsupported statistical metadata {version}")
            }
            Self::Length => f.write_str("statistical metadata length out of range"),
            Self::BufferLength => f.write_str("incorrect statistical metadata buffer length"),
            Self::Provenance(error) => write!(f, "provenance: {error}"),
            Self::Covariance(error) => write!(f, "covariance: {error}"),
            Self::Marginals(error) => write!(f, "marginals: {error}"),
        }
    }
}

impl core::error::Error for StudyStatisticsError {}

/// Borrowed encoded sections in fixed provenance, covariance, marginal order.
///
/// This is a statistical subrecord, not a complete physical measurement
/// descriptor. It neither asserts a joint law nor verifies PSD, unit identity
/// or statistical consistency between the recorded estimators.
#[derive(Debug, Clone, Copy)]
pub struct StudyStatisticsSections<'a> {
    /// Complete versioned provenance record.
    pub provenance: &'a [u8],
    /// Complete versioned packed covariance record.
    pub covariance: &'a [u8],
    /// Complete versioned marginal record.
    pub marginals: &'a [u8],
}

impl<'a> StudyStatisticsSections<'a> {
    fn sections(self) -> [&'a [u8]; 3] {
        [self.provenance, self.covariance, self.marginals]
    }

    /// Compute the exact envelope size without validating nested contents.
    ///
    /// # Errors
    /// Rejects unrepresentable section or total lengths.
    pub fn encoded_len(self) -> Result<usize, StudyStatisticsError> {
        let mut total = OVERHEAD;
        for section in self.sections() {
            u64::try_from(section.len()).map_err(|_| StudyStatisticsError::Length)?;
            total = total
                .checked_add(section.len())
                .ok_or(StudyStatisticsError::Length)?;
        }
        Ok(total)
    }

    /// Validate all nested sections against the archived input width.
    ///
    /// # Errors
    /// Returns the specific nested record error without allocating.
    pub fn validate(
        self,
        width: NonZeroU64,
    ) -> Result<StudyStatisticsMetadata<'a>, StudyStatisticsError> {
        Ok(StudyStatisticsMetadata {
            provenance: StudyProvenance::decode(self.provenance)
                .map_err(StudyStatisticsError::Provenance)?,
            covariance: StudyCovariance::decode(self.covariance, width)
                .map_err(StudyStatisticsError::Covariance)?,
            marginals: StudyMarginals::decode(self.marginals, width)
                .map_err(StudyStatisticsError::Marginals)?,
        })
    }

    /// Encode all three sections in exact caller-owned storage.
    ///
    /// All nested validation and size checks precede writes. The output
    /// contains a magic, version, and three interleaved u64 lengths/records.
    ///
    /// # Errors
    /// Invalid sections, widths or lengths leave the destination unchanged.
    pub fn encode_into(
        self,
        width: NonZeroU64,
        output: &mut [u8],
    ) -> Result<(), StudyStatisticsError> {
        if output.len() != self.encoded_len()? {
            return Err(StudyStatisticsError::BufferLength);
        }
        self.validate(width)?;
        let sections = self.sections();
        let lengths = [
            u64::try_from(sections[0].len()).map_err(|_| StudyStatisticsError::Length)?,
            u64::try_from(sections[1].len()).map_err(|_| StudyStatisticsError::Length)?,
            u64::try_from(sections[2].len()).map_err(|_| StudyStatisticsError::Length)?,
        ];
        output[..8].copy_from_slice(MAGIC);
        output[8..12].copy_from_slice(&VERSION.to_le_bytes());
        let mut offset = 12;
        for (section, length) in sections.into_iter().zip(lengths) {
            output[offset..offset + 8].copy_from_slice(&length.to_le_bytes());
            offset += 8;
            output[offset..offset + section.len()].copy_from_slice(section);
            offset += section.len();
        }
        Ok(())
    }
}

/// Validated borrowed statistical sections from one archive metadata record.
#[derive(Debug, Clone, Copy)]
pub struct StudyStatisticsMetadata<'a> {
    /// Model, estimator and source identities.
    pub provenance: StudyProvenance<'a>,
    /// Packed covariance in archived input coordinates.
    pub covariance: StudyCovariance<'a>,
    /// Marginal descriptors in archived input-column order.
    pub marginals: StudyMarginals<'a>,
}

impl<'a> StudyStatisticsMetadata<'a> {
    /// Decode the entire envelope, rejecting unknown versions and extra bytes.
    ///
    /// # Errors
    /// Returns typed framing, size or nested validation failures.
    pub fn decode(bytes: &'a [u8], width: NonZeroU64) -> Result<Self, StudyStatisticsError> {
        let rest = bytes
            .strip_prefix(MAGIC)
            .ok_or(StudyStatisticsError::InvalidFormat)?;
        let (version, mut rest) = rest
            .split_at_checked(4)
            .ok_or(StudyStatisticsError::InvalidFormat)?;
        let version = u32::from_le_bytes(
            version
                .try_into()
                .map_err(|_| StudyStatisticsError::InvalidFormat)?,
        );
        if version != VERSION {
            return Err(StudyStatisticsError::UnsupportedVersion(version));
        }
        let sections = StudyStatisticsSections {
            provenance: take_section(&mut rest)?,
            covariance: take_section(&mut rest)?,
            marginals: take_section(&mut rest)?,
        };
        if !rest.is_empty() {
            return Err(StudyStatisticsError::InvalidFormat);
        }
        sections.validate(width)
    }
}

fn take_section<'a>(rest: &mut &'a [u8]) -> Result<&'a [u8], StudyStatisticsError> {
    let (length, tail) = rest
        .split_at_checked(8)
        .ok_or(StudyStatisticsError::InvalidFormat)?;
    let length = u64::from_le_bytes(
        length
            .try_into()
            .map_err(|_| StudyStatisticsError::InvalidFormat)?,
    );
    let length = usize::try_from(length).map_err(|_| StudyStatisticsError::Length)?;
    let (section, tail) = tail
        .split_at_checked(length)
        .ok_or(StudyStatisticsError::InvalidFormat)?;
    *rest = tail;
    Ok(section)
}

impl StudyRecord {
    /// Validate statistical metadata using this recovered archive's input width.
    ///
    /// Legacy opaque metadata is not interpreted as a statistical envelope.
    ///
    /// # Errors
    /// Returns typed framing or nested validation errors.
    pub fn statistics_metadata(&self) -> Result<StudyStatisticsMetadata<'_>, StudyStatisticsError> {
        StudyStatisticsMetadata::decode(&self.metadata, self.header.input_columns)
    }
}
