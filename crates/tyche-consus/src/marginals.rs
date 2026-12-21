//! Versioned marginal distribution descriptors in archived input coordinates.

use core::{fmt, num::NonZeroU64};

const MAGIC: &[u8; 8] = b"TYCHDIST";
const VERSION: u32 = 1;
const HEADER: usize = 20;
const ENTRY: usize = 20;

/// A recorded marginal law, not a sampling implementation or a joint law.
///
/// Values use the archived column coordinates. In particular, a normal
/// standard deviation is an interval quantity, not an affine point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StudyMarginal {
    /// No parametric marginal law is supplied. Do not infer a uniform law
    /// from experimental design bounds or independence from this descriptor.
    Unspecified,
    /// Point mass at the given coordinate.
    Fixed(f64),
    /// Continuous uniform distribution on a finite, nonempty interval.
    Uniform {
        /// Lower endpoint.
        lower: f64,
        /// Upper endpoint.
        upper: f64,
    },
    /// Normal distribution with positive finite standard deviation.
    Normal {
        /// Mean in the archived coordinates.
        mean: f64,
        /// Standard deviation in the corresponding interval units.
        standard_deviation: f64,
    },
}

impl StudyMarginal {
    fn parts(self) -> (u32, f64, f64) {
        match self {
            Self::Unspecified => (0, 0.0, 0.0),
            Self::Fixed(value) => (1, value, 0.0),
            Self::Uniform { lower, upper } => (2, lower, upper),
            Self::Normal {
                mean,
                standard_deviation,
            } => (3, mean, standard_deviation),
        }
    }

    fn from_parts(kind: u32, a: f64, b: f64) -> Result<Self, StudyMarginalError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(StudyMarginalError::InvalidParameter);
        }
        match kind {
            0 if a.to_bits() == 0 && b.to_bits() == 0 => Ok(Self::Unspecified),
            1 if b.to_bits() == 0 => Ok(Self::Fixed(a)),
            2 if a < b => Ok(Self::Uniform { lower: a, upper: b }),
            3 if b > 0.0 => Ok(Self::Normal {
                mean: a,
                standard_deviation: b,
            }),
            0..=3 => Err(StudyMarginalError::InvalidParameter),
            _ => Err(StudyMarginalError::UnknownKind(kind)),
        }
    }
}

/// Invalid marginal descriptor or record framing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StudyMarginalError {
    /// Missing or incorrect header.
    InvalidFormat,
    /// Unsupported wire version.
    UnsupportedVersion(u32),
    /// Unsupported marginal tag.
    UnknownKind(u32),
    /// Nonfinite or invalid parameters, or noncanonical unused fields.
    InvalidParameter,
    /// Number of descriptors differs from the archive input width.
    WidthMismatch,
    /// Record size is inconsistent or outside the addressable range.
    Length,
    /// Caller buffer is not the exact required length.
    BufferLength,
}

impl fmt::Display for StudyMarginalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidFormat => f.write_str("invalid marginal framing"),
            Self::UnsupportedVersion(version) => write!(f, "unsupported marginal schema {version}"),
            Self::UnknownKind(kind) => write!(f, "unknown marginal kind {kind}"),
            Self::InvalidParameter => f.write_str("invalid marginal parameters"),
            Self::WidthMismatch => f.write_str("marginal count differs from input columns"),
            Self::Length => f.write_str("invalid marginal record length"),
            Self::BufferLength => f.write_str("incorrect marginal buffer length"),
        }
    }
}

impl core::error::Error for StudyMarginalError {}

/// Validated, borrowed marginal metadata in archive input-column order.
///
/// Decoding and encoding use no heap allocation. There is no independence
/// assertion, joint sampling, unit inference, or claim of distribution fit.
#[derive(Debug, Clone, Copy)]
pub struct StudyMarginals<'a> {
    entries: &'a [[u8; ENTRY]],
}

fn decode_entry(bytes: &[u8; ENTRY]) -> Result<StudyMarginal, StudyMarginalError> {
    let kind = u32::from_le_bytes(bytes[..4].try_into().expect("fixed tag"));
    let a = f64::from_le_bytes(bytes[4..12].try_into().expect("fixed parameter"));
    let b = f64::from_le_bytes(bytes[12..].try_into().expect("fixed parameter"));
    StudyMarginal::from_parts(kind, a, b)
}

impl<'a> StudyMarginals<'a> {
    /// Exact wire length for a nonzero input width.
    ///
    /// # Errors
    /// Rejects sizes outside the addressable range.
    pub fn encoded_len(width: NonZeroU64) -> Result<usize, StudyMarginalError> {
        usize::try_from(width.get())
            .ok()
            .and_then(|n| n.checked_mul(ENTRY))
            .and_then(|n| n.checked_add(HEADER))
            .ok_or(StudyMarginalError::Length)
    }

    /// Encode descriptors into exact caller-owned storage.
    ///
    /// # Errors
    /// Invalid width, length, or parameters leave the destination untouched.
    pub fn encode_into(
        width: NonZeroU64,
        marginals: &[StudyMarginal],
        output: &mut [u8],
    ) -> Result<(), StudyMarginalError> {
        let bytes = Self::encoded_len(width)?;
        if u64::try_from(marginals.len()).ok() != Some(width.get()) {
            return Err(StudyMarginalError::WidthMismatch);
        }
        if output.len() != bytes {
            return Err(StudyMarginalError::BufferLength);
        }
        for marginal in marginals {
            let (kind, a, b) = marginal.parts();
            StudyMarginal::from_parts(kind, a, b)?;
        }
        output[..8].copy_from_slice(MAGIC);
        output[8..12].copy_from_slice(&VERSION.to_le_bytes());
        output[12..HEADER].copy_from_slice(&width.get().to_le_bytes());
        for (destination, marginal) in output[HEADER..].chunks_exact_mut(ENTRY).zip(marginals) {
            let (kind, a, b) = marginal.parts();
            destination[..4].copy_from_slice(&kind.to_le_bytes());
            destination[4..12].copy_from_slice(&a.to_le_bytes());
            destination[12..].copy_from_slice(&b.to_le_bytes());
        }
        Ok(())
    }

    /// Borrow a complete, validated record for the expected archive width.
    ///
    /// # Errors
    /// Rejects unknown versions, malformed framing and invalid parameters.
    pub fn decode(bytes: &'a [u8], expected: NonZeroU64) -> Result<Self, StudyMarginalError> {
        let (header, payload) = bytes
            .split_at_checked(HEADER)
            .ok_or(StudyMarginalError::InvalidFormat)?;
        if &header[..8] != MAGIC {
            return Err(StudyMarginalError::InvalidFormat);
        }
        let version = u32::from_le_bytes(
            header[8..12]
                .try_into()
                .map_err(|_| StudyMarginalError::InvalidFormat)?,
        );
        if version != VERSION {
            return Err(StudyMarginalError::UnsupportedVersion(version));
        }
        let width = u64::from_le_bytes(
            header[12..]
                .try_into()
                .map_err(|_| StudyMarginalError::InvalidFormat)?,
        );
        if width != expected.get() {
            return Err(StudyMarginalError::WidthMismatch);
        }
        if bytes.len() != Self::encoded_len(expected)? {
            return Err(StudyMarginalError::Length);
        }
        let (entries, remainder) = payload.as_chunks::<ENTRY>();
        if !remainder.is_empty() {
            return Err(StudyMarginalError::Length);
        }
        for entry in entries {
            decode_entry(entry)?;
        }
        Ok(Self { entries })
    }

    /// Number of archived input columns.
    #[must_use]
    pub const fn width(self) -> usize {
        self.entries.len()
    }

    /// Descriptor of one column, absent for an out-of-range index.
    #[must_use]
    pub fn entry(self, index: usize) -> Option<StudyMarginal> {
        decode_entry(self.entries.get(index)?).ok()
    }
}
