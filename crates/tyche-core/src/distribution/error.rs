//! Parameter validation failures.

use core::fmt;

/// An invalid distribution parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DistributionError {
    /// The named parameter is NaN or infinite.
    NonFinite {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
    /// The named parameter must be positive and is zero or negative.
    NotPositive {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
    /// The named parameter must be nonnegative and is negative.
    Negative {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
    /// The named probability is outside `[0, 1]`.
    NotProbability {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
    /// A uniform distribution's lower end is not below its upper end.
    EmptyInterval,
    /// A binomial trial count of `2^53` or more, where counts are no longer
    /// exact in binary64.
    TooManyTrials,
}

impl fmt::Display for DistributionError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite { parameter } => {
                write!(
                    formatter,
                    "distribution parameter {parameter} is not finite"
                )
            }
            Self::NotPositive { parameter } => {
                write!(
                    formatter,
                    "distribution parameter {parameter} is not positive"
                )
            }
            Self::Negative { parameter } => {
                write!(formatter, "distribution parameter {parameter} is negative")
            }
            Self::NotProbability { parameter } => {
                write!(
                    formatter,
                    "distribution parameter {parameter} is not in [0, 1]"
                )
            }
            Self::EmptyInterval => formatter.write_str("uniform lower end is not below upper end"),
            Self::TooManyTrials => formatter.write_str("binomial trial count is 2^53 or more"),
        }
    }
}

impl core::error::Error for DistributionError {}

/// Checks that `value` is finite and positive.
pub(crate) fn positive(value: f64, parameter: &'static str) -> Result<f64, DistributionError> {
    if !value.is_finite() {
        Err(DistributionError::NonFinite { parameter })
    } else if value <= 0.0 {
        Err(DistributionError::NotPositive { parameter })
    } else {
        Ok(value)
    }
}

/// Checks that `value` is finite.
pub(crate) fn finite(value: f64, parameter: &'static str) -> Result<f64, DistributionError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(DistributionError::NonFinite { parameter })
    }
}

/// Checks that `value` is a probability.
pub(crate) fn probability(value: f64, parameter: &'static str) -> Result<f64, DistributionError> {
    if value.is_nan() {
        Err(DistributionError::NonFinite { parameter })
    } else if (0.0..=1.0).contains(&value) {
        Ok(value)
    } else {
        Err(DistributionError::NotProbability { parameter })
    }
}
