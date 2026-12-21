//! Versioned provenance metadata for a study archive.

use core::{fmt, str};

const MAGIC: &[u8; 8] = b"TYCHPROV";
const VERSION: u32 = 1;
const HEADER_LEN: usize = 12;

/// Borrowed model, estimator and input-source identities.
///
/// Identifiers are application-owned, nonempty UTF-8 strings. Revisions
/// should identify immutable inputs; this codec preserves them without
/// asserting that they are authentic or resolvable. Unit, distribution
/// and covariance metadata are separate, not inferred from these labels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StudyProvenance<'a> {
    /// Model identifier.
    pub model: &'a str,
    /// Exact model revision.
    pub model_revision: &'a str,
    /// Estimator identifier.
    pub estimator: &'a str,
    /// Exact estimator revision.
    pub estimator_revision: &'a str,
    /// Input source identifier.
    pub source: &'a str,
    /// Exact input source revision.
    pub source_revision: &'a str,
}

/// Invalid provenance framing or caller-owned buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyProvenanceError {
    /// Missing magic, truncated framing or unexpected trailing bytes.
    InvalidFormat,
    /// Unknown provenance schema version.
    UnsupportedVersion(u32),
    /// A required identifier is empty.
    EmptyField,
    /// An identifier is not valid UTF-8.
    InvalidUtf8,
    /// Field or total length is outside the wire or addressable range.
    LengthOverflow,
    /// The output buffer must have exactly the encoded length.
    BufferLength,
}

impl fmt::Display for StudyProvenanceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFormat => formatter.write_str("invalid provenance framing"),
            Self::UnsupportedVersion(version) => {
                write!(formatter, "unsupported provenance schema {version}")
            }
            Self::EmptyField => formatter.write_str("empty provenance identifier"),
            Self::InvalidUtf8 => formatter.write_str("invalid provenance UTF-8"),
            Self::LengthOverflow => formatter.write_str("provenance length out of range"),
            Self::BufferLength => formatter.write_str("incorrect provenance buffer length"),
        }
    }
}

impl core::error::Error for StudyProvenanceError {}

impl<'a> StudyProvenance<'a> {
    fn fields(self) -> [&'a str; 6] {
        [
            self.model,
            self.model_revision,
            self.estimator,
            self.estimator_revision,
            self.source,
            self.source_revision,
        ]
    }

    /// Exact byte count including framing, without allocation.
    ///
    /// # Errors
    /// Rejects empty identifiers and unrepresentable lengths.
    pub fn encoded_len(self) -> Result<usize, StudyProvenanceError> {
        let mut length = HEADER_LEN;
        for field in self.fields() {
            if field.is_empty() {
                return Err(StudyProvenanceError::EmptyField);
            }
            u32::try_from(field.len()).map_err(|_| StudyProvenanceError::LengthOverflow)?;
            length = length
                .checked_add(4)
                .and_then(|n| n.checked_add(field.len()))
                .ok_or(StudyProvenanceError::LengthOverflow)?;
        }
        Ok(length)
    }

    /// Encode into an exact-length caller-owned buffer.
    ///
    /// All validation precedes writes; an invalid call leaves the buffer
    /// untouched. The result can be used as schema-1 archive metadata.
    ///
    /// # Errors
    /// Rejects invalid identifiers, lengths or output size.
    pub fn encode_into(self, output: &mut [u8]) -> Result<(), StudyProvenanceError> {
        if output.len() != self.encoded_len()? {
            return Err(StudyProvenanceError::BufferLength);
        }
        output[..8].copy_from_slice(MAGIC);
        output[8..HEADER_LEN].copy_from_slice(&VERSION.to_le_bytes());
        let mut offset = HEADER_LEN;
        for field in self.fields() {
            let length =
                u32::try_from(field.len()).map_err(|_| StudyProvenanceError::LengthOverflow)?;
            output[offset..offset + 4].copy_from_slice(&length.to_le_bytes());
            offset += 4;
            output[offset..offset + field.len()].copy_from_slice(field.as_bytes());
            offset += field.len();
        }
        Ok(())
    }

    /// Parse the complete provenance record, borrowing from the input bytes.
    ///
    /// No allocation, normalization or implicit version fallback is performed.
    ///
    /// # Errors
    /// Rejects invalid framing, unsupported versions, empty identifiers,
    /// invalid UTF-8 and trailing bytes.
    pub fn decode(bytes: &'a [u8]) -> Result<Self, StudyProvenanceError> {
        let mut rest = bytes
            .strip_prefix(MAGIC)
            .ok_or(StudyProvenanceError::InvalidFormat)?;
        let version = take_u32(&mut rest)?;
        if version != VERSION {
            return Err(StudyProvenanceError::UnsupportedVersion(version));
        }
        let value = Self {
            model: take_field(&mut rest)?,
            model_revision: take_field(&mut rest)?,
            estimator: take_field(&mut rest)?,
            estimator_revision: take_field(&mut rest)?,
            source: take_field(&mut rest)?,
            source_revision: take_field(&mut rest)?,
        };
        if !rest.is_empty() {
            return Err(StudyProvenanceError::InvalidFormat);
        }
        Ok(value)
    }
}

fn take_u32(rest: &mut &[u8]) -> Result<u32, StudyProvenanceError> {
    let (field, tail) = rest
        .split_at_checked(4)
        .ok_or(StudyProvenanceError::InvalidFormat)?;
    *rest = tail;
    let bits = field
        .try_into()
        .map_err(|_| StudyProvenanceError::InvalidFormat)?;
    Ok(u32::from_le_bytes(bits))
}

fn take_field<'a>(rest: &mut &'a [u8]) -> Result<&'a str, StudyProvenanceError> {
    let length =
        usize::try_from(take_u32(rest)?).map_err(|_| StudyProvenanceError::LengthOverflow)?;
    if length == 0 {
        return Err(StudyProvenanceError::EmptyField);
    }
    let (field, tail) = rest
        .split_at_checked(length)
        .ok_or(StudyProvenanceError::InvalidFormat)?;
    *rest = tail;
    str::from_utf8(field).map_err(|_| StudyProvenanceError::InvalidUtf8)
}
