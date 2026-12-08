//! Checked scalar moments backed by the width-one covariance kernel.

use core::num::NonZeroU64;
use eunomia::RealField;

use super::{
    Covariance, CovarianceError, InsufficientSamples, SampleVariance, VariancePolicy, count_as,
};

/// Translation-stable, checked scalar moments.
///
/// This is a scalar facade over `Covariance<T, 1>`, with no separate
/// accumulation algorithm, allocation or additional state. The same range
/// and rounding limitations apply. Failed updates and merges are transactional.
/// Arithmetic failures are explicit. The unchecked accumulator was removed at
/// the 0.6.0 boundary.
///
/// ```compile_fail
/// use tyche_core::Moments;
/// ```
/// ```compile_fail
/// use tyche_core::statistics::Moments;
/// ```
#[must_use]
#[repr(transparent)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CheckedMoments<T>(Covariance<T, 1>);

impl<T: RealField> Default for CheckedMoments<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField> CheckedMoments<T> {
    /// Construct an empty accumulator.
    ///
    /// ```
    /// use tyche_core::{CheckedMoments, SampleVariance};
    /// let mut m = CheckedMoments::<f64>::new();
    /// for value in [1.0, 2.0, 3.0] {
    ///     m.update(value).unwrap();
    /// }
    /// assert_eq!(m.mean().unwrap(), 2.0);
    /// assert_eq!(m.variance::<SampleVariance>().unwrap(), 1.0);
    /// ```
    pub fn new() -> Self {
        Self(Covariance::new())
    }

    /// Number of accepted observations.
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.0.count()
    }

    /// Whether no observations have been accepted.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.count() == 0
    }

    /// Add one scalar observation.
    ///
    /// # Errors
    /// Rejects nonfinite input, count overflow or unrepresentable arithmetic.
    pub fn update(&mut self, value: T) -> Result<(), CovarianceError> {
        self.0.update(&[value])
    }

    /// Add a scalar observation with positive integer multiplicity.
    ///
    /// Frequency is literal repetition, not reliability weighting. Work is
    /// independent of the multiplicity and state is unchanged on failure.
    ///
    /// # Errors
    /// Rejects nonfinite input, count overflow or unrepresentable arithmetic.
    pub fn update_frequency(
        &mut self,
        value: T,
        frequency: NonZeroU64,
    ) -> Result<(), CovarianceError> {
        self.0.update_frequency(&[value], frequency)
    }

    /// Merge a partition without re-reading its observations.
    ///
    /// # Errors
    /// Rejects count overflow or unrepresentable arithmetic.
    pub fn merge(&mut self, other: Self) -> Result<(), CovarianceError> {
        self.0.merge(other.0)
    }

    /// Arithmetic mean.
    ///
    /// # Errors
    /// Rejects an empty accumulator.
    pub fn mean(&self) -> Result<T, CovarianceError> {
        self.0.mean().map(|[value]| value)
    }

    /// Centered sum of squared deviations.
    #[must_use]
    pub const fn centered_sum(&self) -> T {
        self.0.centered_products()[0][0]
    }

    /// Variance under an explicit denominator policy.
    ///
    /// # Errors
    /// Rejects an undefined denominator or unrepresentable result.
    pub fn variance<P: VariancePolicy<T>>(&self) -> Result<T, CovarianceError> {
        self.0.covariance::<P>().map(|[[value]]| value)
    }

    /// Standard deviation under an explicit denominator policy.
    /// Built-in policies preserve a representable root even if the variance
    /// itself would underflow. Custom policies define their own root contract.
    ///
    /// # Errors
    /// Rejects an undefined denominator, negative variance or
    /// unrepresentable result.
    pub fn standard_deviation<P: VariancePolicy<T>>(&self) -> Result<T, CovarianceError> {
        if self.count() < P::MINIMUM_SAMPLES {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(P::MINIMUM_SAMPLES, self.count()),
            ));
        }
        P::standard_deviation(self.count(), self.centered_sum())
    }

    /// Estimated standard error of the arithmetic mean for IID observations.
    ///
    /// Returns the sample standard deviation (denominator n-1) divided by
    /// the square root of n. This is not a confidence bound or an estimator
    /// for correlated or reliability-weighted observations. Frequency counts
    /// denote literal observations; the caller must establish independence.
    /// Reuses the checked root with no new state or allocation.
    ///
    /// # Errors
    /// Rejects fewer than two observations or unrepresentable arithmetic.
    pub fn iid_mean_standard_error(&self) -> Result<T, CovarianceError> {
        let deviation = self.standard_deviation::<SampleVariance>()?;
        let result = deviation / count_as::<T>(self.count()).sqrt();
        if !result.is_finite() || (result == T::ZERO && deviation != T::ZERO) {
            return Err(CovarianceError::Unrepresentable);
        }
        Ok(result)
    }
}
