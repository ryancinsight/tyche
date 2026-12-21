//! Reliability-weighted statistics using the shared centered kernel.

use core::fmt;
use eunomia::RealField;

use super::{Covariance, CovarianceError};
use crate::statistics::InsufficientSamples;

/// Failure of a reliability-weighted statistic.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReliabilityError {
    /// A weight is not strictly positive and finite.
    InvalidWeight,
    /// A checked statistical operation failed.
    Statistics(CovarianceError),
}

impl From<CovarianceError> for ReliabilityError {
    fn from(error: CovarianceError) -> Self {
        Self::Statistics(error)
    }
}

impl fmt::Display for ReliabilityError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidWeight => {
                formatter.write_str("reliability weight must be positive and finite")
            }
            Self::Statistics(error) => fmt::Display::fmt(error, formatter),
        }
    }
}

impl core::error::Error for ReliabilityError {}

/// Mergeable fixed-width covariance for positive fixed relative reliability weights.
///
/// Unlike integer frequency weights, each update counts one observation.
/// Population covariance divides by total weight W; reliability covariance
/// divides by W - sum(w²)/W, the unbiased denominator for independent
/// observations with a common covariance matrix and fixed weights. It is not a
/// universal correction for importance, survey or inverse-variance weights.
/// Effective sample size is W²/sum(w²), a weight-concentration diagnostic,
/// not an estimate of the number of independent observations.
///
/// State and arithmetic are native T. Weights may be rescaled by a common
/// positive factor when all intermediates remain representable; finite
/// precision and extreme relative weights can limit accuracy. Invalid
/// operations leave state unchanged. No allocation or separate recurrence.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct ReliabilityCovariance<T, const N: usize> {
    centered: Covariance<T, N>,
    total_weight: T,
    denominator: T,
    normalized_squares: T,
}

impl<T: RealField, const N: usize> Default for ReliabilityCovariance<T, N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField, const N: usize> ReliabilityCovariance<T, N> {
    /// Construct an empty accumulator.
    pub fn new() -> Self {
        Self {
            centered: Covariance::new(),
            total_weight: T::ZERO,
            denominator: T::ZERO,
            normalized_squares: T::ZERO,
        }
    }

    /// Accepted observation count (not sum of weights).
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.centered.count()
    }

    /// Sum of accepted weights.
    #[must_use]
    pub const fn total_weight(&self) -> T {
        self.total_weight
    }

    /// Add one observation and its positive, finite weight.
    ///
    /// # Errors
    /// Rejects invalid weights, nonfinite values and unrepresentable arithmetic.
    pub fn update(&mut self, observation: &[T; N], weight: T) -> Result<(), ReliabilityError> {
        if !weight.is_finite() || weight <= T::ZERO {
            return Err(ReliabilityError::InvalidWeight);
        }
        let mut singleton = Self::new();
        singleton.centered.update(observation)?;
        singleton.total_weight = weight;
        singleton.normalized_squares = T::ONE;
        self.merge(singleton)
    }

    /// Combine two independently accumulated partitions.
    ///
    /// # Errors
    /// Rejects count overflow or unrepresentable arithmetic transactionally.
    pub fn merge(&mut self, other: Self) -> Result<(), ReliabilityError> {
        if other.count() == 0 {
            return Ok(());
        }
        if self.count() == 0 {
            *self = other;
            return Ok(());
        }
        let count = self
            .count()
            .checked_add(other.count())
            .ok_or(CovarianceError::CountOverflow)?;
        let total = self.total_weight + other.total_weight;
        if !total.is_finite() {
            return Err(CovarianceError::Unrepresentable.into());
        }
        let a = self.total_weight / total;
        let b = other.total_weight / total;
        // Multiply the smaller weight by the larger fraction, avoiding
        // underflow in the smaller fraction when evaluating the cross term.
        let cross = if self.total_weight <= other.total_weight {
            self.total_weight * b
        } else {
            other.total_weight * a
        };
        // D = a D_a + b D_b + 2 W_a W_b / W. No subtraction of
        // nearly equal W and sum(w²)/W, including dominant-weight cases.
        let denominator = a * self.denominator + b * other.denominator + cross + cross;
        let normalized_squares = a * a * self.normalized_squares + b * b * other.normalized_squares;
        if a == T::ZERO
            || b == T::ZERO
            || cross <= T::ZERO
            || !denominator.is_finite()
            || denominator <= T::ZERO
            || !normalized_squares.is_finite()
            || normalized_squares <= T::ZERO
        {
            return Err(CovarianceError::Unrepresentable.into());
        }
        // `combine_weighted` is transactional in place, so no copy of the
        // accumulator is needed; the scalars are committed after it succeeds.
        self.centered.combine_weighted(
            count,
            (b, cross),
            &other.centered.origin,
            &other.centered.mean_offset,
            |row, col| other.centered.sums[row][col],
        )?;
        self.total_weight = total;
        self.denominator = denominator;
        self.normalized_squares = normalized_squares;
        Ok(())
    }

    /// Weighted mean vector.
    ///
    /// # Errors
    /// Rejects empty input.
    pub fn mean(&self) -> Result<[T; N], ReliabilityError> {
        Ok(self.centered.mean()?)
    }

    /// Weighted population covariance (divide by total weight).
    ///
    /// # Errors
    /// Rejects empty input or unrepresentable output.
    pub fn population_covariance(&self) -> Result<[[T; N]; N], ReliabilityError> {
        self.covariance(self.total_weight, 1)
    }

    /// Reliability-corrected covariance (divide by W - sum(w²)/W).
    ///
    /// # Errors
    /// Rejects fewer than two observations or unrepresentable output.
    pub fn reliability_covariance(&self) -> Result<[[T; N]; N], ReliabilityError> {
        self.covariance(self.denominator, 2)
    }

    fn covariance(&self, denominator: T, minimum: u64) -> Result<[[T; N]; N], ReliabilityError> {
        if self.count() < minimum {
            return Err(
                CovarianceError::InsufficientSamples(InsufficientSamples::new(
                    minimum,
                    self.count(),
                ))
                .into(),
            );
        }
        let mut result = [[T::ZERO; N]; N];
        for (row, sums) in self.centered.centered_products().iter().enumerate() {
            for (col, &sum) in sums.iter().enumerate().skip(row) {
                let value = sum / denominator;
                if !value.is_finite() || (value == T::ZERO && sum != T::ZERO) {
                    return Err(CovarianceError::Unrepresentable.into());
                }
                result[row][col] = value;
                result[col][row] = value;
            }
        }
        Ok(result)
    }

    /// Kish effective sample size, based only on relative weight concentration.
    ///
    /// # Errors
    /// Rejects empty input or unrepresentable output.
    pub fn effective_sample_size(&self) -> Result<T, ReliabilityError> {
        if self.count() == 0 {
            return Err(
                CovarianceError::InsufficientSamples(InsufficientSamples::new(1, 0)).into(),
            );
        }
        let result = T::ONE / self.normalized_squares;
        if !result.is_finite() {
            return Err(CovarianceError::Unrepresentable.into());
        }
        Ok(result)
    }
}

/// Scalar facade over width-one reliability covariance.
///
/// Preserves the scalar API and weight semantics without a second
/// accumulation algorithm or additional state.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
#[repr(transparent)]
pub struct ReliabilityMoments<T>(ReliabilityCovariance<T, 1>);

impl<T: RealField> Default for ReliabilityMoments<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField> ReliabilityMoments<T> {
    /// Construct an empty accumulator.
    pub fn new() -> Self {
        Self(ReliabilityCovariance::new())
    }

    /// Accepted observation count (not sum of weights).
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.0.count()
    }

    /// Sum of accepted weights.
    #[must_use]
    pub const fn total_weight(&self) -> T {
        self.0.total_weight()
    }

    /// Add one scalar and its positive, finite weight.
    ///
    /// # Errors
    /// Rejects invalid weights, nonfinite input or unrepresentable arithmetic.
    pub fn update(&mut self, value: T, weight: T) -> Result<(), ReliabilityError> {
        self.0.update(&[value], weight)
    }

    /// Merge two independently accumulated partitions.
    ///
    /// # Errors
    /// Rejects count overflow or unrepresentable arithmetic transactionally.
    pub fn merge(&mut self, other: Self) -> Result<(), ReliabilityError> {
        self.0.merge(other.0)
    }

    /// Weighted mean.
    ///
    /// # Errors
    /// Rejects empty input.
    pub fn mean(&self) -> Result<T, ReliabilityError> {
        self.0.mean().map(|[value]| value)
    }

    /// Weighted population variance.
    ///
    /// # Errors
    /// Rejects empty input or unrepresentable output.
    pub fn population_variance(&self) -> Result<T, ReliabilityError> {
        self.0.population_covariance().map(|[[value]]| value)
    }

    /// Reliability-corrected variance for fixed relative weights.
    ///
    /// # Errors
    /// Rejects fewer than two observations or unrepresentable output.
    pub fn reliability_variance(&self) -> Result<T, ReliabilityError> {
        self.0.reliability_covariance().map(|[[value]]| value)
    }

    /// Kish effective sample size; not an independence diagnostic.
    ///
    /// # Errors
    /// Rejects empty input or unrepresentable output.
    pub fn effective_sample_size(&self) -> Result<T, ReliabilityError> {
        self.0.effective_sample_size()
    }
}
