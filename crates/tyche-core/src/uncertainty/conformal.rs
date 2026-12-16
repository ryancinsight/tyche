//! Finite-sample split-conformal rank.

use super::{ConformalError, PredictionInterval};
use core::cmp::Ordering;
use eunomia::RealField;

/// Validated split-conformal miscoverage policy.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConformalCalibrator<T> {
    miscoverage: T,
}

impl<T: RealField> ConformalCalibrator<T> {
    /// Construct with `0 < alpha < 1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::uncertainty::ConformalCalibrator;
    ///
    /// let cal = ConformalCalibrator::new(0.1_f64).unwrap();
    /// assert!((cal.miscoverage() - 0.1).abs() < f64::EPSILON);
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects invalid alpha.
    pub fn new(miscoverage: T) -> Result<Self, ConformalError<T>> {
        if !miscoverage.is_finite() || miscoverage <= T::ZERO || miscoverage >= T::ONE {
            return Err(ConformalError::InvalidMiscoverage(miscoverage));
        }
        Ok(Self { miscoverage })
    }
    /// Miscoverage.
    #[must_use]
    pub const fn miscoverage(self) -> T {
        self.miscoverage
    }
    /// Sort caller scores and return the corrected order statistic or positive infinity.
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, or non-finite scores.
    pub fn calibrate_in_place(self, scores: &mut [T]) -> Result<T, ConformalError<T>> {
        validate_scores(scores)?;
        scores.sort_unstable_by(|left, right| {
            if left < right {
                Ordering::Less
            } else if left > right {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        });
        Ok(self.select_sorted(scores))
    }
    /// Return the corrected quantile from an already nondecreasing score slice.
    ///
    /// This borrowed form performs no allocation or mutation. The selected
    /// position is the first integer rank not less than
    /// `ceil((n+1)(1-alpha))`; therefore it equals the finite-sample corrected
    /// order statistic or positive infinity when the rank exceeds the score count.
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, non-finite, or decreasing scores.
    pub fn calibrate_sorted(self, scores: &[T]) -> Result<T, ConformalError<T>> {
        validate_scores(scores)?;
        for (index, pair) in scores.windows(2).enumerate() {
            if pair[1] < pair[0] {
                return Err(ConformalError::InvalidScore {
                    index: index + 1,
                    value: pair[1],
                });
            }
        }
        Ok(self.select_sorted(scores))
    }
    /// Form a symmetric interval.
    pub fn interval(self, prediction: T, radius: T) -> PredictionInterval<T> {
        PredictionInterval::new(prediction - radius, prediction + radius)
    }

    fn select_sorted(self, scores: &[T]) -> T {
        // ceil(m * (1-alpha)) = m - floor(m * alpha). Multiplying the
        // exact significand by m needs at most 117 bits on 64-bit systems.
        let (mantissa, shift) = crate::statistics::binary_parts(self.miscoverage.to_f64());
        let product = (scores.len() as u128 + 1) * u128::from(mantissa);
        let tail = if shift >= 128 { 0 } else { product >> shift };
        let tail = usize::try_from(tail).expect("alpha < 1 bounds tail by score count");
        scores
            .get(scores.len() - tail)
            .copied()
            .unwrap_or(T::INFINITY)
    }
}

fn validate_scores<T: RealField>(scores: &[T]) -> Result<(), ConformalError<T>> {
    if scores.is_empty() {
        return Err(ConformalError::EmptyScores);
    }
    for (index, &score) in scores.iter().enumerate() {
        if !score.is_finite() || score < T::ZERO {
            return Err(ConformalError::InvalidScore {
                index,
                value: score,
            });
        }
    }
    Ok(())
}
