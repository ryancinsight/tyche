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
    /// A shape parameter (degrees of freedom, a gamma shape, a beta
    /// parameter) below the smallest normal binary64 number, where its half
    /// or its reciprocal is no longer representable.
    Subnormal {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
    /// A parameter above `2^46` where the distribution's argument, rounded
    /// to binary64, is off by so much against the distribution's width that
    /// the first-order correction no longer holds (a gamma shape with a scale
    /// that is not a power of two, `F` degrees of freedom). Planned to lift
    /// once Eunomia takes double-word arguments.
    TooLarge {
        /// Parameter name as in the constructor's documentation.
        parameter: &'static str,
    },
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
            Self::Subnormal { parameter } => {
                write!(
                    formatter,
                    "distribution parameter {parameter} is below the normal range"
                )
            }
            Self::TooLarge { parameter } => {
                write!(
                    formatter,
                    "distribution parameter {parameter} is above 2^46"
                )
            }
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

/// Checks that a shape parameter is finite, positive and normal.
pub(crate) fn shape_parameter(
    value: f64,
    parameter: &'static str,
) -> Result<f64, DistributionError> {
    let value = positive(value, parameter)?;
    if value < f64::MIN_POSITIVE {
        return Err(DistributionError::Subnormal { parameter });
    }
    Ok(value)
}

/// `2^46`: the largest gamma shape (with a scale that is not a power of
/// two) and `F` degrees of freedom whose results keep a few ulps out to the
/// far tails with a first-order correction for their rounded argument.
pub(crate) const LARGEST_WIDE_SHAPE: f64 = 70_368_744_177_664.0;

/// Checks that `value` is at most [`LARGEST_WIDE_SHAPE`].
pub(crate) fn wide_enough(value: f64, parameter: &'static str) -> Result<f64, DistributionError> {
    if value > LARGEST_WIDE_SHAPE {
        return Err(DistributionError::TooLarge { parameter });
    }
    Ok(value)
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
