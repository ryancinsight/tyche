//! Dense hard-assignment histogram and Shannon information in nats.
//!
//! Estimators reject any nonfinite observation (rather than silently assigning
//! it a category or changing the population between marginal and joint
//! estimates). Constant channels are valid and occupy category zero. Soft
//! assignment and Parzen kernels have different semantics and are not used here.

use alloc::vec::Vec;
use core::fmt;

use super::histogram::{BinGrid, ClampOutOfRange, GridError};

/// Maximum dense histogram length (32 MiB of binary64 entries).
pub const MAX_HISTOGRAM_CELLS: usize = 4_194_304;

/// Invalid input to a hard-assignment information estimator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum InformationError {
    /// No channels or observations.
    Empty,
    /// Fewer than two bins.
    TooFewBins,
    /// Channels have different lengths.
    LengthMismatch,
    /// A sample is not finite.
    NonFinite {
        /// Zero-based channel.
        channel: usize,
        /// Zero-based sample index.
        index: usize,
    },
    /// Dense histogram size exceeds the configured maximum.
    TooManyCells,
    /// Histogram allocation failed.
    AllocationFailed,
    /// Input probabilities are not a finite, normalized mass function.
    InvalidProbabilities,
    /// Histogram range cannot be represented.
    Grid(GridError),
}

impl fmt::Display for InformationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => formatter.write_str("empty information sample"),
            Self::TooFewBins => {
                formatter.write_str("information estimator requires at least two bins")
            }
            Self::LengthMismatch => formatter.write_str("channel lengths differ"),
            Self::NonFinite { channel, index } => {
                write!(
                    formatter,
                    "nonfinite observation at channel {channel}, index {index}"
                )
            }
            Self::TooManyCells => formatter.write_str("dense histogram exceeds 4_194_304 cells"),
            Self::AllocationFailed => formatter.write_str("histogram allocation failed"),
            Self::InvalidProbabilities => formatter.write_str("invalid probability mass function"),
            Self::Grid(error) => fmt::Display::fmt(error, formatter),
        }
    }
}

impl core::error::Error for InformationError {}

/// Compute normalized probabilities in row-major channel order.
///
/// Each variable uses its own finite range and equal-width intervals (with a
/// closed last interval). A constant variable maps to bin zero. Every channel
/// must be finite and have the same positive length. The output sums to one
/// up to floating-point rounding.
///
/// # Errors
/// Invalid shapes, nonfinite samples, unrepresentable grids, size overflow or
/// allocation failure are reported explicitly.
#[expect(
    clippy::cast_precision_loss,
    reason = "normalization expresses the count in binary64"
)]
pub fn hard_histogram<T: Copy + Into<f64>>(
    channels: &[&[T]],
    bins: usize,
) -> Result<Vec<f64>, InformationError> {
    let len = channels.first().ok_or(InformationError::Empty)?.len();
    if len == 0 {
        return Err(InformationError::Empty);
    }
    if bins < 2 {
        return Err(InformationError::TooFewBins);
    }
    let cells = channels.iter().try_fold(1usize, |size, _| {
        size.checked_mul(bins)
            .filter(|&count| count <= MAX_HISTOGRAM_CELLS)
            .ok_or(InformationError::TooManyCells)
    })?;
    let mut grids = Vec::new();
    grids
        .try_reserve_exact(channels.len())
        .map_err(|_| InformationError::AllocationFailed)?;
    for (channel, values) in channels.iter().enumerate() {
        if values.len() != len {
            return Err(InformationError::LengthMismatch);
        }
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for (index, &sample) in values.iter().enumerate() {
            let value = sample.into();
            if !value.is_finite() {
                return Err(InformationError::NonFinite { channel, index });
            }
            min = min.min(value);
            max = max.max(value);
        }
        // Constant coordinates are a point mass, not an invalid uniform grid.
        let grid = if min < max {
            Some(
                BinGrid::<ClampOutOfRange>::uniform(min, max, bins)
                    .map_err(InformationError::Grid)?,
            )
        } else {
            None
        };
        grids.push(grid);
    }

    let mut probabilities = Vec::new();
    probabilities
        .try_reserve_exact(cells)
        .map_err(|_| InformationError::AllocationFailed)?;
    probabilities.resize(cells, 0.0);
    // No sample-sized allocation; validate ranges once before the counting pass.
    for index in 0..len {
        let mut cell = 0;
        for (axis, (channel, grid)) in channels.iter().zip(&grids).enumerate() {
            let bin = match grid {
                Some(grid) => {
                    grid.index(channel[index].into())
                        .ok_or(InformationError::NonFinite {
                            channel: axis,
                            index,
                        })?
                }
                None => 0,
            };
            cell = cell * bins + bin;
        }
        probabilities[cell] += 1.0;
    }
    let total = len as f64;
    for probability in &mut probabilities {
        *probability /= total;
    }
    Ok(probabilities)
}

/// Shannon entropy of a normalized, nonnegative probability mass function.
///
/// Zero entries contribute zero. The normalization tolerance is 1e-10,
/// with compensated summation; a mass slightly above one within that tolerance
/// is treated as one. Returns entropy in natural-log units (nats).
///
/// # Errors
/// Rejects empty, nonfinite, negative or unnormalized probabilities.
pub fn entropy_from_probabilities(probabilities: &[f64]) -> Result<f64, InformationError> {
    let mut sum = 0.0_f64;
    let mut correction = 0.0_f64;
    for &p in probabilities {
        if !(0.0..=1.0 + 1e-10).contains(&p) {
            return Err(InformationError::InvalidProbabilities);
        }
        let y = p - correction;
        let next = sum + y;
        correction = (next - sum) - y;
        sum = next;
    }
    if (sum - 1.0).abs() > 1e-10 {
        return Err(InformationError::InvalidProbabilities);
    }
    Ok(entropy_of_valid_pmf(probabilities))
}

fn entropy_of_valid_pmf(probabilities: &[f64]) -> f64 {
    probabilities
        .iter()
        .filter(|&&p| p > 0.0)
        .map(|&p| {
            let mass = p.min(1.0);
            -mass * <f64 as eunomia::FloatElement>::ln(mass)
        })
        .sum()
}

/// Hard-assignment Shannon entropy of one or more channels in nats.
///
/// # Errors
/// Propagates invalid input and allocation failures from [`hard_histogram`].
pub fn hard_entropy<T: Copy + Into<f64>>(
    channels: &[&[T]],
    bins: usize,
) -> Result<f64, InformationError> {
    Ok(entropy_of_valid_pmf(&hard_histogram(channels, bins)?))
}

/// Marginal and joint entropies from one bivariate histogram in nats.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairEntropies {
    /// Entropy of the first channel.
    pub first: f64,
    /// Entropy of the second channel.
    pub second: f64,
    /// Joint entropy of the two channels.
    pub joint: f64,
}

/// Compute consistent marginal and joint entropies with one histogram pass.
///
/// # Errors
/// Propagates invalid input and allocation failures from [`hard_histogram`].
pub fn hard_pair_entropies<T: Copy + Into<f64>>(
    a: &[T],
    b: &[T],
    bins: usize,
) -> Result<PairEntropies, InformationError> {
    let joint = hard_histogram(&[a, b], bins)?;
    let mut first = Vec::new();
    let mut second = Vec::new();
    first
        .try_reserve_exact(bins)
        .map_err(|_| InformationError::AllocationFailed)?;
    second
        .try_reserve_exact(bins)
        .map_err(|_| InformationError::AllocationFailed)?;
    first.resize(bins, 0.0);
    second.resize(bins, 0.0);
    for (row, probabilities) in joint.chunks_exact(bins).enumerate() {
        first[row] = probabilities.iter().sum();
        for (col, &p) in probabilities.iter().enumerate() {
            second[col] += p;
        }
    }
    Ok(PairEntropies {
        first: entropy_of_valid_pmf(&first),
        second: entropy_of_valid_pmf(&second),
        joint: entropy_of_valid_pmf(&joint),
    })
}
