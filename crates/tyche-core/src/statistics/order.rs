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

    pub(crate) fn as_binary64(self) -> f64 {
        super::count_as::<f64>(self.numerator) / super::count_as::<f64>(self.denominator.get())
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

    // Exact inverse-CDF rank of a rounded IEEE binary64 probability.
    // Product has at most 117 bits; very large denominator shifts imply rank one.
    pub(crate) fn binary64_quantile(self, probability: f64) -> Result<T, OrderError> {
        if !(0.0..=1.0).contains(&probability) {
            return Err(OrderError::InvalidProbability);
        }
        let bits = probability.to_bits();
        let exponent = u32::try_from((bits >> 52) & 0x7ff).expect("eleven bits");
        let fraction = bits & ((1_u64 << 52) - 1);
        let (significand, shift) = if exponent == 0 {
            (fraction, 1074)
        } else {
            (fraction | (1_u64 << 52), 1075 - exponent)
        };
        let count = u64::try_from(self.values.len()).expect("supported pointer width");
        let product = u128::from(count) * u128::from(significand);
        let rank = if shift >= 128 {
            u128::from(product != 0)
        } else {
            product.div_ceil(1_u128 << shift)
        };
        let index = usize::try_from(rank.saturating_sub(1)).expect("rank bounded by slice length");
        Ok(self.values[index])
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
