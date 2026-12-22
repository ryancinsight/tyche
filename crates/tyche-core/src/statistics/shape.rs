//! Population standardized third and fourth central moments.

use core::fmt;
use eunomia::RealField;

use super::{CheckedMoments, CovarianceError, PopulationVariance, count_as};

/// Failure of a batch shape estimate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShapeError {
    /// Fewer than two observations.
    InsufficientSamples,
    /// The input contains a nonfinite observation.
    NonFinite {
        /// Zero-based observation index.
        index: usize,
    },
    /// Standardized moments are undefined for zero variance.
    Constant,
    /// Translation, normalization or final arithmetic exceeds scalar range.
    Unrepresentable,
    /// The shared checked second-moment kernel rejected an intermediate.
    Moments(CovarianceError),
}

impl fmt::Display for ShapeError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InsufficientSamples => formatter.write_str("shape requires two observations"),
            Self::NonFinite { index } => write!(formatter, "nonfinite observation at {index}"),
            Self::Constant => formatter.write_str("shape requires positive variance"),
            Self::Unrepresentable => formatter.write_str("shape arithmetic out of range"),
            Self::Moments(error) => fmt::Display::fmt(error, formatter),
        }
    }
}

impl core::error::Error for ShapeError {}

/// Population-denominator standardized shape of a finite, nonconstant sample.
///
/// These are the unadjusted descriptive estimators, not unbiased or
/// small-sample bias-corrected estimates of distribution shape.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShapeStatistics<T> {
    skewness: T,
    excess_kurtosis: T,
}

impl<T: Copy> ShapeStatistics<T> {
    /// Signed third central moment divided by population variance to the 3/2 power.
    pub const fn skewness(self) -> T {
        self.skewness
    }

    /// Fourth central moment divided by squared population variance, minus three.
    pub const fn excess_kurtosis(self) -> T {
        self.excess_kurtosis
    }
}

// Kahan-compensated accumulation step, shared by the standardized power sums
// here and the entropy terms in `information`. Second moments and mean remain
// owned by CheckedMoments.
#[inline]
pub(super) fn add_compensated<T: RealField>(sum: &mut T, correction: &mut T, value: T) {
    let adjusted = value - *correction;
    let next = *sum + adjusted;
    *correction = (next - *sum) - adjusted;
    *sum = next;
}

/// Compute unadjusted population skewness and excess kurtosis from borrowed data.
///
/// Uses three linear passes on ordinary inputs and constant extra storage, with no heap
/// allocation or input mutation. First subtract the first observation and
/// normalize by the largest absolute translated observation. If translation
/// overflows, retry the scale scan at zero origin and normalize directly by
/// the largest absolute observation. Reuse the
/// checked covariance kernel for the normalized mean and population variance,
/// then accumulate the third and fourth central powers with compensation.
/// Shape is dimensionless; the normalization avoids raising physical-scale
/// values to large powers. Native floating-point rounding still applies,
/// especially to skewness near zero. No bias correction is implied.
///
/// # Errors
/// Rejects fewer than two observations, nonfinite values, constant data,
/// unrepresentable translation/normalization or shared moment arithmetic.
pub fn sample_shape<T: RealField>(values: &[T]) -> Result<ShapeStatistics<T>, ShapeError> {
    if values.len() < 2 {
        return Err(ShapeError::InsufficientSamples);
    }
    let (origin, scale) = match translated_scale(values, values[0]) {
        Ok(scale) => (values[0], scale),
        // Zero is an exact origin for all finite observations, so even
        // opposite-sign extremes fit before division by the common scale.
        Err(ShapeError::Unrepresentable) => (T::ZERO, translated_scale(values, T::ZERO)?),
        Err(error) => return Err(error),
    };
    if scale == T::ZERO {
        return Err(ShapeError::Constant);
    }

    let mut moments = CheckedMoments::new();
    for &value in values {
        let delta = value - origin;
        let normalized = delta / scale;
        if !normalized.is_finite() || (normalized == T::ZERO && delta != T::ZERO) {
            return Err(ShapeError::Unrepresentable);
        }
        moments.update(normalized).map_err(ShapeError::Moments)?;
    }
    let mean = moments.mean().map_err(ShapeError::Moments)?;
    let variance = moments
        .variance::<PopulationVariance>()
        .map_err(ShapeError::Moments)?;
    if variance <= T::ZERO {
        return Err(ShapeError::Constant);
    }

    let mut third = T::ZERO;
    let mut fourth = T::ZERO;
    let mut third_correction = T::ZERO;
    let mut fourth_correction = T::ZERO;
    for &value in values {
        let centered = (value - origin) / scale - mean;
        let square = centered * centered;
        add_compensated(&mut third, &mut third_correction, square * centered);
        add_compensated(&mut fourth, &mut fourth_correction, square * square);
    }
    let count = count_as::<T>(moments.count());
    // Divide successively, not by powers of variance that may underflow.
    let skewness = (third / count / variance) / variance.sqrt();
    let excess_kurtosis = (fourth / count / variance) / variance - T::from_f64(3.0);
    if !skewness.is_finite() || !excess_kurtosis.is_finite() {
        return Err(ShapeError::Unrepresentable);
    }
    Ok(ShapeStatistics {
        skewness,
        excess_kurtosis,
    })
}

fn translated_scale<T: RealField>(values: &[T], origin: T) -> Result<T, ShapeError> {
    let mut scale = T::ZERO;
    for (index, &value) in values.iter().enumerate() {
        if !value.is_finite() {
            return Err(ShapeError::NonFinite { index });
        }
        let delta = value - origin;
        if !delta.is_finite() {
            return Err(ShapeError::Unrepresentable);
        }
        scale = scale.max_scalar(delta.abs());
    }
    Ok(scale)
}
