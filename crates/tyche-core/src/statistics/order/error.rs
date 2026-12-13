//! Order-statistic construction and query failures.

use core::fmt;

/// Failure to construct or query a finite sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrderError {
    /// No observations were supplied.
    Empty,
    /// A nonfinite observation was supplied.
    NonFinite {
        /// Zero-based observation index.
        index: usize,
    },
    /// The observation is smaller than its predecessor.
    Unsorted {
        /// Zero-based index of the decreasing observation.
        index: usize,
    },
    /// A rational or floating probability lies outside its finite unit interval.
    InvalidProbability,
    /// A requested statistic has an intermediate or result outside the finite range.
    Unrepresentable,
}

impl fmt::Display for OrderError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => formatter.write_str("empty sample"),
            Self::NonFinite { index } => write!(formatter, "nonfinite observation at {index}"),
            Self::Unsorted { index } => write!(formatter, "decreasing observation at {index}"),
            Self::InvalidProbability => {
                formatter.write_str("probability outside the finite unit interval")
            }
            Self::Unrepresentable => formatter.write_str("order statistic out of range"),
        }
    }
}

impl core::error::Error for OrderError {}
