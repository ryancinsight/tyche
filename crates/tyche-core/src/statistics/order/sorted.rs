//! Validated borrowed views of already sorted observations.

use core::num::NonZeroU64;
use eunomia::RealField;

use super::OrderError;
use super::interpolation::midpoint;
use super::probability::{
    EmpiricalProbability, LinearQuantileProbability, UnitProbability, binary_ratio,
};

/// Nonempty, finite, nondecreasing borrowed observations.
///
/// Construction validates in O(n) time. Rank, median and IQR queries use
/// O(1) time; MAD uses O(n) time. Queries allocate no memory and never
/// mutate the input. Ties (including signed zeros)
/// remain in the supplied order; no observations are silently discarded.
#[derive(Debug, Clone, Copy)]
pub struct SortedSample<'a, T> {
    values: &'a [T],
}

impl<'a, T: RealField> SortedSample<'a, T> {
    /// Validate and borrow an already sorted sample.
    ///
    /// # Errors
    /// Rejects an empty slice, nonfinite observations or decreasing order.
    pub fn new(values: &'a [T]) -> Result<Self, OrderError> {
        if values.is_empty() {
            return Err(OrderError::Empty);
        }
        for (index, value) in values.iter().enumerate() {
            if !value.is_finite() {
                return Err(OrderError::NonFinite { index });
            }
            if index > 0 && *value < values[index - 1] {
                return Err(OrderError::Unsorted { index });
            }
        }
        Ok(Self { values })
    }

    /// Smallest observation.
    #[must_use]
    pub fn minimum(self) -> T {
        self.values[0]
    }

    /// Largest observation.
    #[must_use]
    pub fn maximum(self) -> T {
        self.values[self.values.len() - 1]
    }

    /// Empirical inverse-CDF quantile (Hyndman-Fan type 1).
    ///
    /// For n observations and probability p, select one-based rank
    /// max(1, ceil(n p)). No interpolation; p=0 selects the minimum.
    #[must_use]
    pub fn empirical_quantile(self, probability: EmpiricalProbability) -> T {
        self.values[probability.index(self.values.len())]
    }

    /// Type-1 quantile of a binary64 probability in `[0, 1]`, with the rank
    /// `max(1, ceil(n p))` computed exactly from the binary value.
    pub(crate) fn empirical_quantile_binary(self, probability: f64) -> T {
        debug_assert!((0.0..=1.0).contains(&probability));
        self.values[super::probability::binary_lower_rank_index(probability, self.values.len())]
    }

    /// Legacy floor-rank quantile: zero-based index `min(floor(n*p), n-1)`.
    ///
    /// The rank is computed exactly from the rational probability. This is
    /// neither Hyndman-Fan type 1 nor the `lower` variant of type 7. At an
    /// interior empirical-CDF jump it selects the following observation.
    /// `p=0` and `p=1` select the minimum and maximum respectively.
    #[must_use]
    pub fn floor_rank_quantile(self, probability: EmpiricalProbability) -> T {
        self.values[probability.floor_index(self.values.len())]
    }

    /// Type-7 quantile using an exact rational probability (0.7.0 API).
    #[must_use]
    pub fn linear_quantile(self, probability: EmpiricalProbability) -> T {
        self.linear_quantile_with(probability)
    }

    /// Type-7 quantile using a checked binary64 probability (0.7.0 API).
    ///
    /// Superseded by [`Self::linear_quantile_with`], which takes either
    /// probability type; this forwarder is planned for removal in 0.8.0.
    #[must_use]
    pub fn linear_quantile_f64(self, probability: UnitProbability) -> T {
        self.linear_quantile_with(probability)
    }

    /// Linearly interpolated quantile (Hyndman-Fan type 7).
    ///
    /// Interpolate the observations adjacent to the rank `(n-1)*p`. The
    /// probability's type fixes the rank contract
    /// (see [`LinearQuantileProbability`]):
    ///
    /// - [`EmpiricalProbability`] computes the rank exactly; rank arithmetic
    ///   never passes through floating point. Interpolation is evaluated in
    ///   binary64 for every scalar format (exact for binary64), then rounded
    ///   into the sample type. Midpoint interpolation agrees
    ///   with [`Self::median`].
    /// - [`UnitProbability`] is a checked floating-settings bridge: both
    ///   `(n-1)*p` and the interpolation are computed in binary64, then
    ///   rounded once into the sample's scalar. This retains small weights
    ///   whose products fit binary32 even when the weights themselves do not.
    ///
    /// Endpoints and constant samples are returned directly. No extrapolation
    /// or nonfinite output is introduced for finite inputs, and neither input
    /// scale nor rank semantics are inferred from the numeric value.
    #[must_use]
    pub fn linear_quantile_with<P: LinearQuantileProbability>(self, probability: P) -> T {
        let (index, weight) = probability.linear_rank(self.values.len());
        match weight {
            None => self.values[index],
            Some(weight) => weight.interpolate(self.values[index], self.values[index + 1]),
        }
    }

    /// Type 7 for a binary64 fraction, retaining the 0.6.1 rank contract.
    ///
    /// When the reduced binary fraction has a denominator that fits `u64`,
    /// its rank is evaluated exactly through [`Self::linear_quantile_with`]. For
    /// smaller fractions whose reduced denominator does not fit, this uses
    /// the rounded binary64 rank of a [`UnitProbability`]. Prefer
    /// [`EmpiricalProbability`] or [`UnitProbability`] when choosing a rank
    /// contract explicitly in new code.
    ///
    /// # Errors
    /// Rejects nonfinite probabilities and values outside the unit interval.
    pub fn linear_fraction(self, probability: f64) -> Result<T, OrderError> {
        let checked = UnitProbability::new(probability)?;
        Ok(match binary_ratio(probability) {
            Some(exact) => self.linear_quantile_with(exact),
            None => self.linear_quantile_with(checked),
        })
    }

    /// Conventional sample median: middle value or midpoint of the middle pair.
    ///
    /// Unlike the inverse-CDF quantile at one half, an even-length median
    /// interpolates the two middle observations. Native rounding applies.
    #[must_use]
    pub fn median(self) -> T {
        let middle = self.values.len() / 2;
        let upper = self.values[middle];
        if self.values.len() % 2 == 1 {
            return upper;
        }
        let lower = self.values[middle - 1];
        midpoint(lower, upper)
    }

    /// Unscaled median absolute deviation about the conventional sample median.
    ///
    /// The sorted observations on either side of the median define two
    /// nondecreasing distance runs. Merge only through the middle rank:
    /// O(n) time, O(1) extra storage, no sorting, mutation or heap allocation.
    /// No Gaussian consistency factor is applied. An overflowing distance
    /// beyond the selected ranks does not invalidate a representable result.
    ///
    /// # Errors
    /// Rejects a selected deviation outside the finite scalar range.
    pub fn median_absolute_deviation(self) -> Result<T, OrderError> {
        let center = self.median();
        let n = self.values.len();
        let mut left = n / 2;
        let mut right = left;
        let mut lower = T::ZERO;
        let mut upper = T::ZERO;
        for _ in 0..=n / 2 {
            lower = upper;
            let take_left = left > 0
                && (right == n
                    || (center - self.values[left - 1]).abs()
                        <= (self.values[right] - center).abs());
            if take_left {
                left -= 1;
                upper = (center - self.values[left]).abs();
            } else {
                upper = (self.values[right] - center).abs();
                right += 1;
            }
        }
        if !upper.is_finite() {
            return Err(OrderError::Unrepresentable);
        }
        if n % 2 == 1 {
            Ok(upper)
        } else {
            Ok(midpoint(lower, upper))
        }
    }

    /// Interquartile range using empirical inverse-CDF quartiles.
    ///
    /// This is Q(3/4) - Q(1/4) without interpolation or scale adjustment.
    ///
    /// # Errors
    /// Rejects a difference outside the finite scalar range.
    pub fn empirical_iqr(self) -> Result<T, OrderError> {
        const FOUR: NonZeroU64 = NonZeroU64::MIN.saturating_add(3);
        let denominator = FOUR;
        let lower = self.empirical_quantile(EmpiricalProbability {
            numerator: 1,
            denominator,
        });
        let upper = self.empirical_quantile(EmpiricalProbability {
            numerator: 3,
            denominator,
        });
        let difference = upper - lower;
        if !difference.is_finite() {
            return Err(OrderError::Unrepresentable);
        }
        Ok(difference)
    }
}
