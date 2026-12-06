//! Shared checked translated mean step, also used by the covariance kernel.

use eunomia::RealField;

use super::{CovarianceError, InsufficientSamples, count_as};

// Return the between-group difference and a possibly recentered mean pair.
// Keep the operation order identical for mean-only and centered-product users.
pub(crate) fn translated_mean_step<T: RealField>(
    origin: T,
    mean_offset: T,
    other_origin: T,
    other_offset: T,
    ratio: T,
) -> Result<(T, T, T), CovarianceError> {
    let origin_delta = other_origin - origin;
    let offset_delta = other_offset - mean_offset;
    let difference = origin_delta + offset_delta;
    let offset = mean_offset + difference * ratio;
    let absolute = origin + offset;
    if !difference.is_finite() || !offset.is_finite() || !absolute.is_finite() {
        return Err(CovarianceError::Unrepresentable);
    }
    // Sterbenz's lemma: subtracting comparable finite magnitudes is exact.
    // Recenter after substantial cancellation, so a later small observation
    // is not lost when subtracting the obsolete, much larger origin.
    let opposite = (origin > T::ZERO && offset < T::ZERO) || (origin < T::ZERO && offset > T::ZERO);
    let half = T::from_f64(0.5);
    let comparable = origin.abs() * half <= offset.abs() && offset.abs() * half <= origin.abs();
    if opposite && comparable {
        Ok((difference, absolute, T::ZERO))
    } else {
        Ok((difference, origin, offset))
    }
}

/// Allocation-free arithmetic mean with no centered-product state or arithmetic.
///
/// Use when only the mean is needed: a representable mean does not require
/// representable variance. The translated recurrence may still reject
/// unrepresentable intermediate differences (for example opposite extremes).
/// Updates are transactional on error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CheckedMean<T> {
    count: u64,
    origin: T,
    offset: T,
}

impl<T: RealField> Default for CheckedMean<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField> CheckedMean<T> {
    /// Construct an empty mean accumulator.
    #[must_use]
    pub fn new() -> Self {
        Self {
            count: 0,
            origin: T::ZERO,
            offset: T::ZERO,
        }
    }

    /// Number of accepted observations.
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.count
    }

    /// Whether no observations have been accepted.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Add one finite observation.
    ///
    /// # Errors
    /// Rejects nonfinite input, count overflow or unrepresentable arithmetic.
    pub fn update(&mut self, value: T) -> Result<(), CovarianceError> {
        if !value.is_finite() {
            return Err(CovarianceError::NonFiniteObservation { coordinate: 0 });
        }
        let count = self
            .count
            .checked_add(1)
            .ok_or(CovarianceError::CountOverflow)?;
        if self.count == 0 {
            self.origin = value;
        } else {
            let (_, origin, offset) = translated_mean_step(
                self.origin,
                self.offset,
                value,
                T::ZERO,
                T::ONE / count_as::<T>(count),
            )?;
            self.origin = origin;
            self.offset = offset;
        }
        self.count = count;
        Ok(())
    }

    /// Return the arithmetic mean.
    ///
    /// # Errors
    /// Rejects an empty accumulator.
    pub fn mean(&self) -> Result<T, CovarianceError> {
        if self.count == 0 {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(1, 0),
            ));
        }
        Ok(self.origin + self.offset)
    }
}

#[cfg(test)]
mod tests {
    use super::CheckedMean;

    #[test]
    fn mean_only_state_has_no_centered_product() {
        assert_eq!(
            size_of::<CheckedMean<f64>>(),
            size_of::<u64>() + 2 * size_of::<f64>()
        );
    }
}
