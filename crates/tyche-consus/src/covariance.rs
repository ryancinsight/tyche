//! Versioned packed covariance metadata in archived input coordinates.

use core::{fmt, num::NonZeroU64};

const MAGIC: &[u8; 8] = b"TYCHCOVR";
const VERSION: u32 = 1;
const HEADER: usize = 24;

/// Interpretation of the recorded covariance entries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
#[non_exhaustive]
pub enum StudyCovarianceKind {
    /// Model-supplied covariance estimate.
    Model = 1,
    /// Empirical population covariance (denominator n).
    Population = 2,
    /// Empirical sample covariance (denominator n-1).
    Sample = 3,
}

/// Invalid covariance record or caller-owned encoding buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyCovarianceError {
    /// Invalid magic or truncated header.
    InvalidFormat,
    /// Unknown wire schema.
    UnsupportedVersion(u32),
    /// Unknown covariance interpretation.
    UnknownKind(u32),
    /// Matrix width differs from the archive input-column count.
    WidthMismatch,
    /// Packed matrix size is unrepresentable or inconsistent.
    Length,
    /// A matrix entry is not finite.
    NonFinite,
    /// A diagonal entry is negative.
    NegativeVariance,
    /// Destination buffer does not have the exact encoded length.
    BufferLength,
}

impl fmt::Display for StudyCovarianceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFormat => formatter.write_str("invalid covariance framing"),
            Self::UnsupportedVersion(version) => {
                write!(formatter, "unsupported covariance schema {version}")
            }
            Self::UnknownKind(kind) => write!(formatter, "unknown covariance kind {kind}"),
            Self::WidthMismatch => {
                formatter.write_str("covariance width differs from input columns")
            }
            Self::Length => formatter.write_str("invalid covariance length"),
            Self::NonFinite => formatter.write_str("nonfinite covariance entry"),
            Self::NegativeVariance => formatter.write_str("negative covariance diagonal"),
            Self::BufferLength => formatter.write_str("incorrect covariance buffer length"),
        }
    }
}

impl core::error::Error for StudyCovarianceError {}

/// Borrowed binary64 covariance record, ordered by archived input columns.
///
/// The lower triangle is stored once, including its diagonal. Values are
/// expressed in the recorded column coordinates; no implicit unit conversion
/// or dimensional inference occurs. Aequitas unit metadata must be associated
/// separately. Framing, finiteness and nonnegative diagonals are checked;
/// this record does not certify positive semidefiniteness or sampling validity.
#[derive(Debug, Clone, Copy)]
pub struct StudyCovariance<'a> {
    kind: StudyCovarianceKind,
    width: usize,
    entries: &'a [[u8; 8]],
}

fn triangle(n: usize) -> Option<usize> {
    let next = n.checked_add(1)?;
    if n.is_multiple_of(2) {
        (n / 2).checked_mul(next)
    } else {
        n.checked_mul(next / 2)
    }
}

fn shape(width: NonZeroU64) -> Result<(usize, usize, usize), StudyCovarianceError> {
    let width = usize::try_from(width.get()).map_err(|_| StudyCovarianceError::Length)?;
    let entries = triangle(width).ok_or(StudyCovarianceError::Length)?;
    let bytes = entries
        .checked_mul(8)
        .and_then(|n| n.checked_add(HEADER))
        .ok_or(StudyCovarianceError::Length)?;
    Ok((width, entries, bytes))
}

fn validate(
    width: usize,
    mut entries: impl Iterator<Item = f64>,
) -> Result<(), StudyCovarianceError> {
    for row in 0..width {
        for col in 0..=row {
            let value = entries.next().ok_or(StudyCovarianceError::Length)?;
            if !value.is_finite() {
                return Err(StudyCovarianceError::NonFinite);
            }
            if row == col && value < 0.0 {
                return Err(StudyCovarianceError::NegativeVariance);
            }
        }
    }
    if entries.next().is_some() {
        return Err(StudyCovarianceError::Length);
    }
    Ok(())
}

impl<'a> StudyCovariance<'a> {
    /// Exact wire length for the specified input-column count.
    ///
    /// # Errors
    /// Rejects sizes outside the addressable range.
    pub fn encoded_len(width: NonZeroU64) -> Result<usize, StudyCovarianceError> {
        shape(width).map(|(_, _, bytes)| bytes)
    }

    /// Encode a row-major packed lower triangle into exact caller storage.
    ///
    /// No allocation or numerical covariance computation is performed.
    /// Validation precedes all destination writes.
    ///
    /// # Errors
    /// Rejects invalid size, nonfinite entries or negative diagonal entries.
    pub fn encode_into(
        kind: StudyCovarianceKind,
        width: NonZeroU64,
        packed: &[f64],
        output: &mut [u8],
    ) -> Result<(), StudyCovarianceError> {
        let (n, entries, bytes) = shape(width)?;
        if packed.len() != entries {
            return Err(StudyCovarianceError::Length);
        }
        if output.len() != bytes {
            return Err(StudyCovarianceError::BufferLength);
        }
        validate(n, packed.iter().copied())?;
        output[..8].copy_from_slice(MAGIC);
        output[8..12].copy_from_slice(&VERSION.to_le_bytes());
        output[12..16].copy_from_slice(&(kind as u32).to_le_bytes());
        output[16..HEADER].copy_from_slice(&width.get().to_le_bytes());
        for (destination, value) in output[HEADER..].chunks_exact_mut(8).zip(packed) {
            destination.copy_from_slice(&value.to_le_bytes());
        }
        Ok(())
    }

    /// Decode and borrow a complete record, checking the archive's input width.
    ///
    /// # Errors
    /// Rejects malformed framing, unknown version or kind, width mismatch,
    /// invalid length, nonfinite entries and negative diagonal entries.
    pub fn decode(
        bytes: &'a [u8],
        expected_width: NonZeroU64,
    ) -> Result<Self, StudyCovarianceError> {
        let (header, payload) = bytes
            .split_at_checked(HEADER)
            .ok_or(StudyCovarianceError::InvalidFormat)?;
        if &header[..8] != MAGIC {
            return Err(StudyCovarianceError::InvalidFormat);
        }
        let version = u32::from_le_bytes(
            header[8..12]
                .try_into()
                .map_err(|_| StudyCovarianceError::InvalidFormat)?,
        );
        if version != VERSION {
            return Err(StudyCovarianceError::UnsupportedVersion(version));
        }
        let kind = match u32::from_le_bytes(
            header[12..16]
                .try_into()
                .map_err(|_| StudyCovarianceError::InvalidFormat)?,
        ) {
            1 => StudyCovarianceKind::Model,
            2 => StudyCovarianceKind::Population,
            3 => StudyCovarianceKind::Sample,
            other => return Err(StudyCovarianceError::UnknownKind(other)),
        };
        let width = u64::from_le_bytes(
            header[16..HEADER]
                .try_into()
                .map_err(|_| StudyCovarianceError::InvalidFormat)?,
        );
        if width != expected_width.get() {
            return Err(StudyCovarianceError::WidthMismatch);
        }
        let (width, count, expected_bytes) = shape(expected_width)?;
        if bytes.len() != expected_bytes {
            return Err(StudyCovarianceError::Length);
        }
        let (entries, remainder) = payload.as_chunks::<8>();
        if !remainder.is_empty() || entries.len() != count {
            return Err(StudyCovarianceError::Length);
        }
        validate(width, entries.iter().copied().map(f64::from_le_bytes))?;
        Ok(Self {
            kind,
            width,
            entries,
        })
    }

    /// Recorded covariance interpretation.
    #[must_use]
    pub const fn kind(self) -> StudyCovarianceKind {
        self.kind
    }

    /// Number of input columns.
    #[must_use]
    pub const fn width(self) -> usize {
        self.width
    }

    /// Symmetric matrix entry in O(1) time; absent for an out-of-range index.
    #[must_use]
    pub fn entry(self, row: usize, col: usize) -> Option<f64> {
        if row >= self.width || col >= self.width {
            return None;
        }
        let index = triangle(row.max(col))?.checked_add(row.min(col))?;
        self.entries.get(index).copied().map(f64::from_le_bytes)
    }
}
