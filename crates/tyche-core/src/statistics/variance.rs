//! Explicit variance denominator policies.

use super::{CovarianceError, InsufficientSamples, count_as};
use eunomia::RealField;

/// A statically selected variance convention.
pub trait VariancePolicy<T: RealField> {
    /// Minimum observation count.
    const MINIMUM_SAMPLES: u64;
    /// Convert centered sum into variance.
    ///
    /// # Errors
    ///
    /// Rejects an undefined denominator.
    fn variance(count: u64, centered_sum: T) -> Result<T, InsufficientSamples>;

    /// Convert centered sum into standard deviation under this policy.
    /// The default takes the square root of the policy's variance. Built-in
    /// denominator policies avoid premature underflow of the variance.
    /// # Errors
    /// Rejects an undefined denominator, invalid moments or unrepresentable result.
    fn standard_deviation(count: u64, centered_sum: T) -> Result<T, CovarianceError> {
        let variance =
            Self::variance(count, centered_sum).map_err(CovarianceError::InsufficientSamples)?;
        checked_root(variance, centered_sum)
    }
}

fn checked_root<T: RealField>(variance: T, centered_sum: T) -> Result<T, CovarianceError> {
    if !variance.is_finite()
        || variance < T::ZERO
        || (variance == T::ZERO && centered_sum != T::ZERO)
    {
        return Err(CovarianceError::Unrepresentable);
    }
    Ok(variance.sqrt())
}

pub(super) fn denominator_root<T: RealField>(sum: T, denominator: T) -> Result<T, CovarianceError> {
    if !sum.is_finite() || sum < T::ZERO {
        return Err(CovarianceError::Unrepresentable);
    }
    let variance = sum / denominator;
    // In this range a subnormal variance may round away even though its
    // square root is representable. The divisor is a positive u64 count.
    if variance < T::EPSILON && sum > T::ZERO {
        let result = sum.sqrt() / denominator.sqrt();
        if result.is_finite() && result > T::ZERO {
            Ok(result)
        } else {
            Err(CovarianceError::Unrepresentable)
        }
    } else {
        checked_root(variance, sum)
    }
}

/// Zero-sized population variance (`n` denominator).
#[must_use]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct PopulationVariance;

impl<T: RealField> VariancePolicy<T> for PopulationVariance {
    const MINIMUM_SAMPLES: u64 = 1;
    fn variance(count: u64, centered_sum: T) -> Result<T, InsufficientSamples> {
        if count == 0 {
            return Err(InsufficientSamples::new(
                <Self as VariancePolicy<T>>::MINIMUM_SAMPLES,
                count,
            ));
        }
        Ok(centered_sum / count_as(count))
    }

    fn standard_deviation(count: u64, centered_sum: T) -> Result<T, CovarianceError> {
        if count == 0 {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(1, count),
            ));
        }
        denominator_root(centered_sum, count_as(count))
    }
}

/// Zero-sized sample variance (`n-1` denominator).
#[must_use]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SampleVariance;

impl<T: RealField> VariancePolicy<T> for SampleVariance {
    const MINIMUM_SAMPLES: u64 = 2;
    fn variance(count: u64, centered_sum: T) -> Result<T, InsufficientSamples> {
        if count < <Self as VariancePolicy<T>>::MINIMUM_SAMPLES {
            return Err(InsufficientSamples::new(
                <Self as VariancePolicy<T>>::MINIMUM_SAMPLES,
                count,
            ));
        }
        Ok(centered_sum / count_as(count - 1))
    }

    fn standard_deviation(count: u64, centered_sum: T) -> Result<T, CovarianceError> {
        if count < 2 {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(2, count),
            ));
        }
        denominator_root(centered_sum, count_as(count - 1))
    }
}
