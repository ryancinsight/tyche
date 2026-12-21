//! Exact rational and checked binary64 probabilities, and the rank each implies.

use core::num::{NonZeroU64, NonZeroUsize};
use eunomia::RealField;

use super::OrderError;
use super::interpolation::{interpolate_fraction, interpolate_rational, rounded_ratio};

// Precondition: finite probability in [0, 1]. The significand is at most
// 53 bits, so multiplication by a 64-bit observation count fits in u128.
pub(super) fn binary_parts(probability: f64) -> (u64, u64) {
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

// Zero-based type-1 index `max(1, ceil(n p)) - 1` of a binary64 probability
// in [0, 1], exact: n * significand fits u128 and the shift is a power of two.
pub(super) fn binary_lower_rank_index(probability: f64, len: usize) -> usize {
    let (significand, shift) = binary_parts(probability);
    let count = u64::try_from(len).expect("supported pointer width");
    let product = u128::from(count) * u128::from(significand);
    let rank = if shift >= 128 {
        u128::from(product != 0)
    } else {
        product.div_ceil(1_u128 << shift)
    };
    usize::try_from(rank.saturating_sub(1)).expect("rank bounded by slice length")
}

// Reduce a finite binary64 probability to a u64 ratio when its denominator
// fits. The binary input is retained exactly, without decimal quantization.
pub(super) fn binary_ratio(probability: f64) -> Option<EmpiricalProbability> {
    let (significand, shift) = binary_parts(probability);
    if significand == 0 {
        return Some(EmpiricalProbability {
            numerator: 0,
            denominator: NonZeroU64::MIN,
        });
    }
    let zeros = u64::from(significand.trailing_zeros());
    let reduced_shift = shift - zeros;
    if reduced_shift >= 64 {
        return None;
    }
    Some(EmpiricalProbability {
        numerator: significand >> zeros,
        denominator: NonZeroU64::new(1_u64 << reduced_shift)
            .expect("a fitting power of two is positive"),
    })
}

/// Exact rational probability for explicitly named quantile estimators.
///
/// The denominator is positive and the numerator is in its inclusive range.
/// Unlike scalar probabilities this representation cannot round a rank across
/// an integer boundary. The queried method determines the estimator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EmpiricalProbability {
    pub(super) numerator: u64,
    pub(super) denominator: NonZeroU64,
}

impl EmpiricalProbability {
    /// Construct a probability in the closed unit interval.
    ///
    /// # Errors
    /// Rejects a numerator greater than the denominator.
    pub const fn new(numerator: u64, denominator: NonZeroU64) -> Result<Self, OrderError> {
        if numerator > denominator.get() {
            return Err(OrderError::InvalidProbability);
        }
        Ok(Self {
            numerator,
            denominator,
        })
    }

    /// The probability correctly rounded to binary64.
    pub(crate) fn to_binary64(self) -> f64 {
        rounded_ratio(self.numerator, self.denominator.get())
    }

    /// Exact numerator supplied at construction.
    #[must_use]
    pub const fn numerator(self) -> u64 {
        self.numerator
    }

    /// Positive denominator supplied at construction.
    #[must_use]
    pub const fn denominator(self) -> NonZeroU64 {
        self.denominator
    }

    /// Exact zero-based legacy floor rank `min(floor(n*p), n-1)`.
    ///
    /// The nonzero count guarantees a valid index without prescribing an
    /// observation type, ordering, missing-data policy, or selection algorithm.
    /// This is useful for unit-bearing, integer, or IEEE-total-ordered samples.
    #[must_use]
    pub fn floor_rank_index(self, len: NonZeroUsize) -> usize {
        self.floor_index(len.get())
    }

    /// Ascending index for the largest threshold met by at least this fraction.
    /// At zero coverage select the maximum. Empty samples have no threshold.
    #[must_use]
    pub fn upper_tail_index(self, len: usize) -> Option<usize> {
        len.checked_sub(1).map(|last| last - self.index(len))
    }

    pub(super) fn scaled(self, count: usize) -> (usize, u64) {
        let count = u64::try_from(count).expect("supported pointer width");
        let product = u128::from(count) * u128::from(self.numerator);
        let denominator = u128::from(self.denominator.get());
        (
            usize::try_from(product / denominator).expect("rank bounded by slice length"),
            u64::try_from(product % denominator).expect("remainder below u64 denominator"),
        )
    }

    pub(super) fn floor_index(self, len: usize) -> usize {
        self.scaled(len).0.min(len - 1)
    }

    pub(super) fn index(self, len: usize) -> usize {
        let count = u64::try_from(len).expect("supported pointer width");
        let rank = (u128::from(count) * u128::from(self.numerator))
            .div_ceil(u128::from(self.denominator.get()));
        usize::try_from(rank.saturating_sub(1)).expect("rank bounded by slice length")
    }
}

/// Checked binary64 probability for floating-rank interpolation.
///
/// Use [`EmpiricalProbability`] for exact rational ranks. This type keeps
/// dynamic floating settings (including subnormal probabilities) without
/// quantizing them to a rational grid. A type-7 query rounds `(n-1) * p` in
/// binary64 before locating its adjacent observations; that contract is
/// intentionally distinct from the exact rational APIs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitProbability(f64);

impl UnitProbability {
    /// Validate a fraction on the closed interval `[0, 1]`.
    ///
    /// # Errors
    /// Rejects nonfinite values and values outside `[0, 1]`.
    pub fn new(fraction: f64) -> Result<Self, OrderError> {
        if !fraction.is_finite() || !(0.0..=1.0).contains(&fraction) {
            return Err(OrderError::InvalidProbability);
        }
        Ok(Self(fraction))
    }

    /// Validate a percentage on `[0, 100]`, then divide by 100 in binary64.
    ///
    /// The named conversion distinguishes a percentage from a fraction.
    ///
    /// # Errors
    /// Rejects nonfinite values and values outside `[0, 100]`.
    pub fn from_percent(percent: f64) -> Result<Self, OrderError> {
        if !percent.is_finite() || !(0.0..=100.0).contains(&percent) {
            return Err(OrderError::InvalidProbability);
        }
        Self::new(percent / 100.0)
    }

    /// The validated binary64 fraction.
    #[must_use]
    pub const fn fraction(self) -> f64 {
        self.0
    }

    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "the checked nonnegative binary64 rank is clamped to the slice; floating rank rounding is this API's explicit contract"
    )]
    fn rounded_rank(self, len: usize) -> (usize, f64) {
        let last = len - 1;
        let rank = self.0 * last as f64;
        let index = (rank as usize).min(last);
        let fraction = if index == last {
            0.0
        } else {
            rank - index as f64
        };
        (index, fraction)
    }
}

/// Probability accepted by the Hyndman-Fan type-7 `linear_quantile` queries.
///
/// The probability's type selects the rank contract, so a single generic
/// query serves both: [`EmpiricalProbability`] computes the rank `(n-1)*p`
/// exactly in rational arithmetic, while [`UnitProbability`] rounds that rank
/// in binary64 and interpolates in binary64 before rounding once into the
/// sample's scalar. Neither contract is inferred from the numeric value. The
/// trait is sealed: these two types are its only implementations.
pub trait LinearQuantileProbability: LinearRank {}

impl LinearQuantileProbability for EmpiricalProbability {}
impl LinearQuantileProbability for UnitProbability {}

/// Sealed rank rule behind [`LinearQuantileProbability`]. It is public only
/// within this private module, so no other crate can implement or name it.
pub trait LinearRank: Copy {
    /// Zero-based lower index of the type-7 rank for `len` observations and,
    /// when the rank is fractional, the weight toward the following one.
    fn linear_rank(self, len: usize) -> (usize, Option<LinearWeight>);
}

impl LinearRank for EmpiricalProbability {
    fn linear_rank(self, len: usize) -> (usize, Option<LinearWeight>) {
        let (index, remainder) = self.scaled(len - 1);
        let weight = (remainder != 0).then_some(LinearWeight::Rational {
            remainder,
            denominator: self.denominator.get(),
        });
        (index, weight)
    }
}

impl LinearRank for UnitProbability {
    fn linear_rank(self, len: usize) -> (usize, Option<LinearWeight>) {
        let (index, fraction) = self.rounded_rank(len);
        (
            index,
            (fraction != 0.0).then_some(LinearWeight::Binary(fraction)),
        )
    }
}

/// Nonzero interpolation weight toward the upper adjacent observation.
#[derive(Debug, Clone, Copy)]
pub enum LinearWeight {
    /// Exact rational weight `remainder / denominator`.
    Rational {
        /// Nonzero remainder of the exact rank.
        remainder: u64,
        /// Denominator of the rational probability.
        denominator: u64,
    },
    /// Rounded binary64 fractional part of the rank.
    Binary(f64),
}

impl LinearWeight {
    /// Interpolate between adjacent observations under this weight's contract.
    pub fn interpolate<T: RealField>(self, lower: T, upper: T) -> T {
        match self {
            Self::Rational {
                remainder,
                denominator,
            } => interpolate_rational(lower, upper, remainder, denominator),
            Self::Binary(fraction) => interpolate_fraction(lower, upper, fraction),
        }
    }
}
