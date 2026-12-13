//! Exact empirical ranks and borrowed order statistics.

use core::{fmt, num::NonZeroU64};
use eunomia::RealField;

/// Failure to construct or query a finite sorted sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrderError {
    /// No observations were supplied.
    Empty,
    /// A nonfinite observation was supplied.
    NonFinite {
        /// Zero-based observation index.
        index: usize,
    },
    /// The observation is smaller than its predecessor.
    Unsorted {
        /// Zero-based index of the decreasing observation.
        index: usize,
    },
    /// The probability numerator exceeds the positive denominator.
    InvalidProbability,
    /// A requested statistic has an intermediate or result outside the finite range.
    Unrepresentable,
}

impl fmt::Display for OrderError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => formatter.write_str("empty sample"),
            Self::NonFinite { index } => write!(formatter, "nonfinite observation at {index}"),
            Self::Unsorted { index } => write!(formatter, "decreasing observation at {index}"),
            Self::InvalidProbability => formatter.write_str("probability exceeds one"),
            Self::Unrepresentable => formatter.write_str("order statistic out of range"),
        }
    }
}

impl core::error::Error for OrderError {}

// Precondition: finite probability in [0, 1]. The significand is at most
// 53 bits, so multiplication by a 64-bit observation count fits in u128.
fn binary_parts(probability: f64) -> (u64, u64) {
    let bits = probability.to_bits();
    let exponent = (bits >> 52) & 2047;
    let significand = bits & ((1 << 52) - 1) | (u64::from(exponent != 0) << 52);
    let shift = 1075 - exponent.max(1);
    (significand, shift)
}

/// Upper-tail index for an exact binary fraction. Widening f32 to f64
/// preserves its value. Use an explicit rational for decimal probabilities.
///
/// # Errors
/// Rejects empty samples and probabilities outside the closed unit interval.
pub fn binary_upper_tail_index(probability: f64, len: usize) -> Result<usize, OrderError> {
    if len == 0 {
        return Err(OrderError::Empty);
    }
    if !(0.0..=1.0).contains(&probability) {
        return Err(OrderError::InvalidProbability);
    }
    let (mantissa, shift) = binary_parts(probability);
    let product = u128::from(mantissa)
        * u128::from(u64::try_from(len).map_err(|_| OrderError::Unrepresentable)?);
    if shift >= 128 {
        return Ok(len - 1);
    }
    let rank = product.div_ceil(1_u128 << shift).max(1);
    Ok(len - usize::try_from(rank).map_err(|_| OrderError::Unrepresentable)?)
}

/// Exact rational probability for empirical inverse-CDF ranks.
///
/// The denominator is positive and the numerator is in its inclusive range.
/// Unlike scalar probabilities this representation cannot round a rank across
/// an integer boundary. It does not imply an interpolated quantile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EmpiricalProbability {
    numerator: u64,
    denominator: NonZeroU64,
}

impl EmpiricalProbability {
    /// Construct a probability in the closed unit interval.
    ///
    /// # Errors
    /// Rejects a numerator greater than the denominator.
    pub fn new(numerator: u64, denominator: NonZeroU64) -> Result<Self, OrderError> {
        if numerator > denominator.get() {
            return Err(OrderError::InvalidProbability);
        }
        Ok(Self {
            numerator,
            denominator,
        })
    }

    /// Ascending index for the largest threshold met by at least this fraction.
    /// At zero coverage select the maximum. Empty samples have no threshold.
    #[must_use]
    pub fn upper_tail_index(self, len: usize) -> Option<usize> {
        len.checked_sub(1).map(|last| last - self.index(len))
    }

    fn split(self, count: usize) -> (usize, u64) {
        let product = u128::from(u64::try_from(count).expect("supported pointer width"))
            * u128::from(self.numerator);
        let denominator = u128::from(self.denominator.get());
        (
            usize::try_from(product / denominator).expect("rank bounded by count"),
            u64::try_from(product % denominator).expect("remainder below denominator"),
        )
    }

    fn floor_index(self, len: usize) -> usize {
        self.split(len).0.min(len - 1)
    }

    fn index(self, len: usize) -> usize {
        let count = u64::try_from(len).expect("supported pointer width");
        let rank = (u128::from(count) * u128::from(self.numerator))
            .div_ceil(u128::from(self.denominator.get()));
        usize::try_from(rank.saturating_sub(1)).expect("rank bounded by slice length")
    }
}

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

    /// Zero-based floor(n p), capped at the last observation.
    #[must_use]
    pub fn floor_rank_quantile(self, p: EmpiricalProbability) -> T {
        self.values[p.floor_index(self.values.len())]
    }

    /// Hyndman-Fan type 7. Compute the bracketing indices exactly before
    /// converting the fractional distance from the nearer endpoint.
    #[must_use]
    pub fn linear_quantile(self, probability: EmpiricalProbability) -> T {
        let (index, remainder) = probability.split(self.values.len() - 1);
        let lower = self.values[index];
        if remainder == 0 {
            return lower;
        }
        let upper = self.values[index + 1];
        let denominator = probability.denominator.get();
        if remainder == denominator - remainder {
            return midpoint(lower, upper);
        }
        let (near, far) = if remainder < denominator - remainder {
            (lower, upper)
        } else {
            (upper, lower)
        };
        let weight = super::count_as::<T>(remainder.min(denominator - remainder))
            / super::count_as::<T>(denominator);
        if lower < T::ZERO && upper > T::ZERO {
            near * (T::ONE - weight) + far * weight
        } else {
            near + (far - near) * weight
        }
    }

    /// Type 7 for a measured fraction, retaining the binary64 input scale.
    /// Prefer `linear_quantile` for exact rational landmarks.
    ///
    /// # Errors
    /// Rejects nonfinite probabilities and values outside the unit interval.
    pub fn linear_fraction(self, probability: f64) -> Result<T, OrderError> {
        if !(0.0..=1.0).contains(&probability) {
            return Err(OrderError::InvalidProbability);
        }
        if probability == 0.0 {
            return Ok(self.minimum());
        }
        let (significand, shift) = binary_parts(probability);
        // For small probabilities reduce powers of two before constructing the ratio.
        let zeros = u64::from(significand.trailing_zeros());
        if shift - zeros < 64 {
            let denominator =
                NonZeroU64::new(1u64 << (shift - zeros)).ok_or(OrderError::InvalidProbability)?;
            return Ok(self.linear_quantile(EmpiricalProbability::new(
                significand >> zeros,
                denominator,
            )?));
        }
        let last = self.values.len() - 1;
        let pos =
            super::count_as::<f64>(u64::try_from(last).map_err(|_| OrderError::Unrepresentable)?)
                * probability;
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "finite nonnegative position bounded by sample length"
        )]
        let index = (pos as usize).min(last);
        let weight = T::from_f64(
            pos - super::count_as::<f64>(
                u64::try_from(index).map_err(|_| OrderError::Unrepresentable)?,
            ),
        );
        let lower = self.values[index];
        let upper = self.values[(index + 1).min(last)];
        Ok(if lower < T::ZERO && upper > T::ZERO {
            lower * (T::ONE - weight) + upper * weight
        } else {
            lower + (upper - lower) * weight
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

// Finite midpoint: avoid overflow while preserving subnormal sums.
fn midpoint<T: RealField>(lower: T, upper: T) -> T {
    let two = T::ONE + T::ONE;
    let sum = lower + upper;
    if sum.is_finite() {
        sum / two
    } else {
        lower / two + upper / two
    }
}

/// Select floor-rank quantiles in request order without a sort or allocation.
/// Validates once, then reuses the remaining partition for increasing ranks.
/// O(N * `values.len()`) worst-case work for N requests.
///
/// # Errors
/// Empty or nonfinite input is rejected before mutation.
pub fn floor_quantiles_in_place<T: RealField, const N: usize>(
    values: &mut [T],
    probabilities: [EmpiricalProbability; N],
) -> Result<[T; N], OrderError> {
    if values.is_empty() {
        return Err(OrderError::Empty);
    }
    if let Some(index) = values.iter().position(|v| !v.is_finite()) {
        return Err(OrderError::NonFinite { index });
    }
    let mut start = 0;
    Ok(probabilities.map(|p| {
        let rank = p.floor_index(values.len());
        if rank < start {
            start = 0;
        }
        let (_, value, _) = values[start..].select_nth_unstable_by(rank - start, |a, b| {
            a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal)
        });
        start = rank + 1;
        *value
    }))
}

#[cfg(test)]
mod rank_tests {
    #![expect(
        clippy::float_cmp,
        reason = "exactly representable rank and binary interpolation fixtures"
    )]
    use super::*;
    fn ratio(n: u64, d: u64) -> EmpiricalProbability {
        EmpiricalProbability::new(n, NonZeroU64::new(d).expect("valid test input"))
            .expect("valid test input")
    }
    #[test]
    fn binary_ranks_do_not_round_the_product() {
        // The exact binary representation of 0.1 is slightly above 1/10.
        assert_eq!(binary_upper_tail_index(0.1, 10), Ok(8));
        assert_eq!(ratio(1, 10).upper_tail_index(10), Some(9));
        assert_eq!(binary_upper_tail_index(0.1_f64.next_down(), 10), Ok(9));
        assert_eq!(binary_upper_tail_index(f64::from_bits(1), 10), Ok(9));
        assert_eq!(binary_upper_tail_index(1., usize::MAX), Ok(0));
        assert_eq!(binary_upper_tail_index(0., 1), Ok(0));
        assert_eq!(
            binary_upper_tail_index(f64::NAN, 10),
            Err(OrderError::InvalidProbability)
        );
    }
    #[test]
    fn distinct_estimators_and_tail() {
        let s = SortedSample::new(&[1., 2., 3., 4.]).expect("valid test input");
        let q = ratio(1, 4);
        assert_eq!(s.empirical_quantile(q), 1.);
        assert_eq!(s.floor_rank_quantile(q), 2.);
        assert_eq!(s.linear_quantile(q), 1.75);
        assert_eq!(s.linear_fraction(0.25), Ok(1.75));
        assert_eq!(s.linear_fraction(1.0), Ok(4.0));
        assert!(s.linear_fraction(f64::NAN).is_err());
        assert_eq!(ratio(95, 100).upper_tail_index(20), Some(1));
        assert_eq!(ratio(98, 100).upper_tail_index(50), Some(1));
        assert_eq!(q.upper_tail_index(0), None);
        assert_eq!(
            SortedSample::new(&[-f64::MAX, f64::MAX])
                .expect("valid test input")
                .linear_quantile(ratio(1, 2)),
            0.
        );
    }
    #[test]
    fn unsorted_repeated_requests_and_invalid_data() {
        let mut a = [4., 1., 3., 2.];
        assert_eq!(
            floor_quantiles_in_place(&mut a, [ratio(1, 1), ratio(0, 1), ratio(1, 4), ratio(1, 4)]),
            Ok([4., 1., 2., 2.])
        );
        let mut invalid = [3., 1., f64::NAN];
        assert_eq!(
            floor_quantiles_in_place(&mut invalid, [ratio(1, 2)]),
            Err(OrderError::NonFinite { index: 2 })
        );
        assert_eq!(invalid[0], 3.);
    }
}
