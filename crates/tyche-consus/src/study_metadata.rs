//! Study metadata binding the statistical record to ordered physical coordinates.

use core::fmt;

use aequitas::unit::{CoordinateDescriptor, CoordinateWireError};
use consus_zarr::Store;

use crate::{
    ArtifactKey, ConsusArchive, StudyArchiveError, StudyHeader, StudyPayload, StudyRecord,
    StudyStatisticsError, StudyStatisticsMetadata,
};

const MAGIC: &[u8; 8] = b"TYCHMETA";
const VERSION: u32 = 1;
const HEADER: usize = 40;

/// Provider descriptors associated with the row-major input and response columns.
#[derive(Clone, Copy, Debug)]
pub struct StudyCoordinates<'a> {
    /// Exact 20-byte Git commit of the Aequitas provider used to define the schema.
    ///
    /// For a new archive use the revision of the Aequitas dependency used to
    /// derive these descriptors. For replay use the revision from the expected
    /// study specification.
    pub provider_revision: [u8; 20],
    /// One descriptor per input column, in array and statistical metadata order.
    pub inputs: &'a [CoordinateDescriptor],
    /// One descriptor per response column, in array order.
    pub responses: &'a [CoordinateDescriptor],
}

/// An invalid study metadata envelope or a different physical schema.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum StudyMetadataError {
    /// Invalid magic, truncation or trailing bytes.
    Framing,
    /// Unsupported envelope version.
    UnsupportedVersion(u32),
    /// A record length exceeds the wire or platform range.
    Length,
    /// The supplied output buffer has an incorrect length.
    BufferLength,
    /// The expected coordinate counts differ from the archived shape.
    Shape,
    /// The provider revision is zero or differs from the expected revision.
    ProviderRevision,
    /// The wrapped statistics are invalid for the archived input width.
    Statistics(StudyStatisticsError),
    /// An ordered descriptor failed Aequitas verification.
    Coordinate {
        /// True for a response column, false for an input column.
        response: bool,
        /// Zero-based column index in the corresponding array.
        column: usize,
        /// Error returned by the coordinate provider.
        error: CoordinateWireError,
    },
}

impl fmt::Display for StudyMetadataError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Framing => f.write_str("invalid study metadata framing"),
            Self::UnsupportedVersion(version) => write!(f, "unsupported study metadata {version}"),
            Self::Length => f.write_str("study metadata length out of range"),
            Self::BufferLength => f.write_str("incorrect study metadata buffer length"),
            Self::Shape => f.write_str("coordinate counts differ from the archived shape"),
            Self::ProviderRevision => f.write_str("incorrect Aequitas provider revision"),
            Self::Statistics(error) => write!(f, "statistics: {error}"),
            Self::Coordinate {
                response,
                column,
                error,
            } => {
                let array = if *response { "response" } else { "input" };
                write!(f, "{array} column {column}: {error}")
            }
        }
    }
}

impl core::error::Error for StudyMetadataError {}

impl<'a> StudyCoordinates<'a> {
    fn validate(self, header: StudyHeader) -> Result<(), StudyMetadataError> {
        if self.provider_revision == [0; 20] {
            return Err(StudyMetadataError::ProviderRevision);
        }
        if u64::try_from(self.inputs.len()).ok() != Some(header.input_columns.get())
            || u64::try_from(self.responses.len()).ok() != Some(header.output_columns.get())
        {
            return Err(StudyMetadataError::Shape);
        }
        Ok(())
    }

    fn columns(self) -> impl Iterator<Item = (bool, usize, CoordinateDescriptor)> + use<'a> {
        self.inputs
            .iter()
            .copied()
            .enumerate()
            .map(|(column, descriptor)| (false, column, descriptor))
            .chain(
                self.responses
                    .iter()
                    .copied()
                    .enumerate()
                    .map(|(column, descriptor)| (true, column, descriptor)),
            )
    }

    /// Compute the exact length for the encoded statistics and both ordered descriptor groups.
    ///
    /// # Errors
    /// Rejects an unrepresentable statistics, descriptor or total length.
    pub fn encoded_len(self, statistics: &[u8]) -> Result<usize, StudyMetadataError> {
        u64::try_from(statistics.len()).map_err(|_| StudyMetadataError::Length)?;
        let initial = HEADER
            .checked_add(statistics.len())
            .ok_or(StudyMetadataError::Length)?;
        self.columns()
            .try_fold(initial, |length, (_, _, descriptor)| {
                let bytes = descriptor_len(descriptor)?;
                length
                    .checked_add(2 + usize::from(bytes))
                    .ok_or(StudyMetadataError::Length)
            })
    }

    /// Encode the validated statistical record and ordered provider coordinates in caller storage.
    ///
    /// # Errors
    /// Rejects invalid sections, widths, revision and lengths before writing.
    pub fn encode_into(
        self,
        header: StudyHeader,
        statistics: &[u8],
        output: &mut [u8],
    ) -> Result<(), StudyMetadataError> {
        self.validate(header)?;
        StudyStatisticsMetadata::decode(statistics, header.input_columns)
            .map_err(StudyMetadataError::Statistics)?;
        let statistics_len =
            u64::try_from(statistics.len()).map_err(|_| StudyMetadataError::Length)?;
        if output.len() != self.encoded_len(statistics)? {
            return Err(StudyMetadataError::BufferLength);
        }
        output[..8].copy_from_slice(MAGIC);
        output[8..12].copy_from_slice(&VERSION.to_le_bytes());
        output[12..32].copy_from_slice(&self.provider_revision);
        output[32..HEADER].copy_from_slice(&statistics_len.to_le_bytes());
        let (section, mut rest) = output[HEADER..].split_at_mut(statistics.len());
        section.copy_from_slice(statistics);
        for (response, column, descriptor) in self.columns() {
            let length = descriptor_len(descriptor)?;
            let (frame, tail) = rest.split_at_mut(2 + usize::from(length));
            frame[..2].copy_from_slice(&length.to_le_bytes());
            descriptor
                .encode(&mut frame[2..])
                .map_err(|error| StudyMetadataError::Coordinate {
                    response,
                    column,
                    error,
                })?;
            rest = tail;
        }
        Ok(())
    }
}

fn descriptor_len(descriptor: CoordinateDescriptor) -> Result<u16, StudyMetadataError> {
    u16::try_from(descriptor.wire_len()).map_err(|_| StudyMetadataError::Length)
}

/// Validated statistical and physical metadata from one archive.
#[derive(Clone, Copy, Debug)]
pub struct StudyMetadata<'a, 'schema> {
    /// Statistical data in the recorded input coordinates.
    pub statistics: StudyStatisticsMetadata<'a>,
    /// Expected physical schema after verification against the stored descriptors.
    pub coordinates: StudyCoordinates<'schema>,
}

impl<'a, 'schema> StudyMetadata<'a, 'schema> {
    /// Recover a complete metadata envelope against the expected ordered schema.
    ///
    /// Statistical values retain their recorded coordinates. Covariance
    /// and normal standard deviation use interval factors only when
    /// converting coordinates in later processing.
    ///
    /// # Errors
    /// Rejects framing, version, statistics, shape, revision or descriptor errors.
    pub fn decode(
        bytes: &'a [u8],
        header: StudyHeader,
        expected: StudyCoordinates<'schema>,
    ) -> Result<Self, StudyMetadataError> {
        expected.validate(header)?;
        let (magic, rest) = bytes
            .split_first_chunk::<8>()
            .ok_or(StudyMetadataError::Framing)?;
        if magic != MAGIC {
            return Err(StudyMetadataError::Framing);
        }
        let (version, rest) = rest
            .split_first_chunk::<4>()
            .ok_or(StudyMetadataError::Framing)?;
        let version = u32::from_le_bytes(*version);
        if version != VERSION {
            return Err(StudyMetadataError::UnsupportedVersion(version));
        }
        let (revision, rest) = rest
            .split_first_chunk::<20>()
            .ok_or(StudyMetadataError::Framing)?;
        if *revision != expected.provider_revision {
            return Err(StudyMetadataError::ProviderRevision);
        }
        let (stat_len, rest) = rest
            .split_first_chunk::<8>()
            .ok_or(StudyMetadataError::Framing)?;
        let stat_len = usize::try_from(u64::from_le_bytes(*stat_len))
            .map_err(|_| StudyMetadataError::Length)?;
        let (statistics, mut rest) = rest
            .split_at_checked(stat_len)
            .ok_or(StudyMetadataError::Framing)?;
        let statistics = StudyStatisticsMetadata::decode(statistics, header.input_columns)
            .map_err(StudyMetadataError::Statistics)?;
        for (response, column, descriptor) in expected.columns() {
            let (length, tail) = rest
                .split_first_chunk::<2>()
                .ok_or(StudyMetadataError::Framing)?;
            let (wire, tail) = tail
                .split_at_checked(usize::from(u16::from_le_bytes(*length)))
                .ok_or(StudyMetadataError::Framing)?;
            descriptor
                .verify_wire(wire)
                .map_err(|error| StudyMetadataError::Coordinate {
                    response,
                    column,
                    error,
                })?;
            rest = tail;
        }
        if !rest.is_empty() {
            return Err(StudyMetadataError::Framing);
        }
        Ok(Self {
            statistics,
            coordinates: expected,
        })
    }
}

impl<S: Store> ConsusArchive<'_, S> {
    /// Persist an archive after validating its entire physical and statistical metadata.
    ///
    /// # Errors
    /// Invalid metadata fails before any store access. Storage, shape and integrity
    /// failures use the same errors as the underlying archive.
    pub fn write_study_with_metadata(
        &mut self,
        prefix: &ArtifactKey<'_>,
        header: StudyHeader,
        payload: StudyPayload<'_>,
        expected: StudyCoordinates<'_>,
    ) -> Result<(), StudyArchiveError> {
        StudyMetadata::decode(payload.metadata, header, expected)
            .map_err(StudyArchiveError::Metadata)?;
        self.write_study(prefix, header, payload)
    }
}

impl StudyRecord {
    /// Validate the recovered archive's metadata against the expected physical schema.
    ///
    /// # Errors
    /// Returns framing, version, statistics, shape, revision or descriptor errors.
    pub fn study_metadata<'schema>(
        &self,
        expected: StudyCoordinates<'schema>,
    ) -> Result<StudyMetadata<'_, 'schema>, StudyMetadataError> {
        StudyMetadata::decode(&self.metadata, self.header, expected)
    }
}
