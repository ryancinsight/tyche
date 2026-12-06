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
    let opposite = (origin > T::ZERO && offset < T::ZERO)
        || (origin < T::ZERO && offset > T::ZERO);
    let half = T::from_f64(0.5);
    let comparable = origin.abs() * half <= offset.abs()
        && offset.abs() * half <= origin.abs();
    if opposite && comparable {
        Ok((difference, absolute, T::ZERO))
    } else {
        Ok((difference, origin, offset))
    }
}

/// Internal scalar mean with no centered-product state or arithmetic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CheckedMean<T> {
    count: u64,
    origin: T,
    offset: T,
}

impl<T: RealField> CheckedMean<T> {
    pub(crate) fn new() -> Self {
        Self {
            count: 0,
            origin: T::ZERO,
            offset: T::ZERO,
        }
    }

    pub(crate) fn update(&mut self, value: T) -> Result<(), CovarianceError> {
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

    pub(crate) fn mean(&self) -> Result<T, CovarianceError> {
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
