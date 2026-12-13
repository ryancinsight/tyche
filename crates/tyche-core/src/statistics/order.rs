//! Exact empirical ranks and borrowed order statistics.

use core::{
    cmp::Ordering,
    fmt,
    num::{NonZeroU64, NonZeroUsize},
};
use eunomia::RealField;

/// Failure to construct or query a finite sample.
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
    /// A rational or floating probability lies outside its finite unit interval.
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
            Self::InvalidProbability => {
                formatter.write_str("probability outside the finite unit interval")
            }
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

// Reduce a finite binary64 probability to a u64 ratio when its denominator
// fits. The binary input is retained exactly, without decimal quantization.
fn binary_ratio(probability: f64) -> Option<EmpiricalProbability> {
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
    numerator: u64,
    denominator: NonZeroU64,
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

    fn scaled(self, count: usize) -> (usize, u64) {
        let count = u64::try_from(count).expect("supported pointer width");
        let product = u128::from(count) * u128::from(self.numerator);
        let denominator = u128::from(self.denominator.get());
        (
            usize::try_from(product / denominator).expect("rank bounded by slice length"),
            u64::try_from(product % denominator).expect("remainder below u64 denominator"),
        )
    }

    fn floor_index(self, len: usize) -> usize {
        self.scaled(len).0.min(len - 1)
    }

    fn index(self, len: usize) -> usize {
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
    fn linear_rank(self, len: usize) -> (usize, f64) {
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

    /// Linearly interpolated quantile (Hyndman-Fan type 7).
    ///
    /// Compute the exact rational rank `(n-1)*p`, then interpolate its adjacent
    /// observations. Rank arithmetic never passes through floating point.
    /// Interpolation is evaluated in binary64 for binary32 samples and in the
    /// native scalar otherwise, then rounded into the sample type. Endpoints
    /// and constant samples are returned directly; midpoint interpolation
    /// agrees with [`Self::median`]. No extrapolation or nonfinite output is
    /// introduced for finite inputs.
    #[must_use]
    pub fn linear_quantile(self, probability: EmpiricalProbability) -> T {
        let (index, remainder) = probability.scaled(self.values.len() - 1);
        if remainder == 0 {
            return self.values[index];
        }
        interpolate_rational(
            self.values[index],
            self.values[index + 1],
            remainder,
            probability.denominator.get(),
        )
    }

    /// Type-7 interpolation with an explicitly rounded binary64 rank.
    ///
    /// This checked floating-settings bridge computes both `(n-1)*p` and the
    /// interpolation in binary64, then rounds once into the sample's scalar.
    /// This retains small weights whose products fit binary32 even when the
    /// weights themselves do not. For exact rational ranks use
    /// [`Self::linear_quantile`]. Neither input scale nor rank semantics are
    /// inferred from the numeric value.
    #[must_use]
    pub fn linear_quantile_f64(self, probability: UnitProbability) -> T {
        let (index, fraction) = probability.linear_rank(self.values.len());
        if fraction == 0.0 {
            return self.values[index];
        }
        interpolate_fraction(self.values[index], self.values[index + 1], fraction)
    }

    /// Type 7 for a binary64 fraction, retaining the 0.6.1 rank contract.
    ///
    /// When the reduced binary fraction has a denominator that fits `u64`,
    /// its rank is evaluated exactly through [`Self::linear_quantile`]. For
    /// smaller fractions whose reduced denominator does not fit, this uses
    /// the rounded binary64 rank of [`Self::linear_quantile_f64`]. Prefer
    /// [`EmpiricalProbability`] or [`UnitProbability`] when choosing a rank
    /// contract explicitly in new code.
    ///
    /// # Errors
    /// Rejects nonfinite probabilities and values outside the unit interval.
    pub fn linear_fraction(self, probability: f64) -> Result<T, OrderError> {
        let checked = UnitProbability::new(probability)?;
        Ok(match binary_ratio(probability) {
            Some(exact) => self.linear_quantile(exact),
            None => self.linear_quantile_f64(checked),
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

/// Nonempty finite observations borrowed for in-place order selection.
///
/// Construction validates in O(n) time before any mutation. Queries partition
/// the borrowed slice without a full sort or heap allocation. Each query is
/// O(n); k separate queries are O(k*n), not O(n) for arbitrary k. The batch
/// floor-rank query reuses increasing-rank suffixes. Ties are numerically
/// equivalent and their relative order, including signed zeros, is unspecified.
#[derive(Debug)]
pub struct SelectionSample<'a, T> {
    values: &'a mut [T],
}

impl<'a, T: RealField> SelectionSample<'a, T> {
    /// Validate and borrow observations without sorting them.
    ///
    /// # Errors
    /// Rejects empty or nonfinite input. An error leaves all observations in
    /// their original order; no observations are silently discarded.
    pub fn new(values: &'a mut [T]) -> Result<Self, OrderError> {
        if values.is_empty() {
            return Err(OrderError::Empty);
        }
        for (index, value) in values.iter().enumerate() {
            if !value.is_finite() {
                return Err(OrderError::NonFinite { index });
            }
        }
        Ok(Self { values })
    }

    /// Select an empirical inverse-CDF quantile (Hyndman-Fan type 1).
    pub fn empirical_quantile(&mut self, probability: EmpiricalProbability) -> T {
        self.select(probability.index(self.values.len()))
    }

    /// Select zero-based rank `min(floor(n*p), n-1)` using an exact rational p.
    pub fn floor_rank_quantile(&mut self, probability: EmpiricalProbability) -> T {
        self.select(probability.floor_index(self.values.len()))
    }

    /// Select a batch of legacy floor ranks, returning results in request order.
    ///
    /// A request with a larger rank selects only the suffix after the preceding
    /// selected rank; repeated ranks reuse that value. A decreasing rank starts
    /// a fresh selection. This is O(k*n) in the general case, O(n) for a fixed
    /// number of quantiles, and uses O(k) caller-owned result storage with no
    /// heap allocation. An empty request array makes no changes.
    pub fn floor_rank_quantiles<const N: usize>(
        &mut self,
        probabilities: [EmpiricalProbability; N],
    ) -> [T; N] {
        let mut output = [T::ZERO; N];
        let mut previous: Option<(usize, T)> = None;
        for (result, probability) in output.iter_mut().zip(probabilities) {
            let index = probability.floor_index(self.values.len());
            let start = match previous {
                Some((previous_index, value)) if index == previous_index => {
                    *result = value;
                    continue;
                }
                Some((previous_index, _)) if index > previous_index => previous_index + 1,
                _ => 0,
            };
            let (_, selected, _) =
                self.values[start..].select_nth_unstable_by(index - start, compare_finite);
            *result = *selected;
            previous = Some((index, *selected));
        }
        output
    }

    /// Select the adjacent observations of an exact rational type-7 quantile.
    ///
    /// Only the needed order statistics are selected; no full sort is performed.
    pub fn linear_quantile(&mut self, probability: EmpiricalProbability) -> T {
        let (index, remainder) = probability.scaled(self.values.len() - 1);
        let lower = self.select(index);
        if remainder == 0 {
            return lower;
        }
        let upper = self.next_after_selected(index);
        interpolate_rational(lower, upper, remainder, probability.denominator.get())
    }

    /// Select a type-7 quantile using an explicitly rounded binary64 rank.
    pub fn linear_quantile_f64(&mut self, probability: UnitProbability) -> T {
        let (index, fraction) = probability.linear_rank(self.values.len());
        let lower = self.select(index);
        if fraction == 0.0 {
            return lower;
        }
        let upper = self.next_after_selected(index);
        interpolate_fraction(lower, upper, fraction)
    }

    /// Conventional sample median, interpolating the middle pair for even n.
    pub fn median(&mut self) -> T {
        let probability = EmpiricalProbability {
            numerator: 1,
            denominator: NonZeroU64::MIN.saturating_add(1),
        };
        self.linear_quantile(probability)
    }

    fn select(&mut self, index: usize) -> T {
        let (_, selected, _) = self.values.select_nth_unstable_by(index, compare_finite);
        *selected
    }

    fn next_after_selected(&self, index: usize) -> T {
        self.values[index + 1..]
            .iter()
            .copied()
            .reduce(|left, right| if left < right { left } else { right })
            .expect("fractional rank has a successor")
    }
}

/// Select floor-rank quantiles in request order without a sort or allocation.
///
/// Retains the 0.6.1 public entry point and delegates to [`SelectionSample`].
/// Validation precedes mutation, increasing ranks reuse the remaining
/// partition, and repeated ranks reuse their selected observation.
/// O(N * `values.len()`) worst-case work for N requests.
///
/// # Errors
/// Empty or nonfinite input is rejected before mutation.
pub fn floor_quantiles_in_place<T: RealField, const N: usize>(
    values: &mut [T],
    probabilities: [EmpiricalProbability; N],
) -> Result<[T; N], OrderError> {
    Ok(SelectionSample::new(values)?.floor_rank_quantiles(probabilities))
}

fn compare_finite<T: RealField>(left: &T, right: &T) -> Ordering {
    if left < right {
        Ordering::Less
    } else if left > right {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "only the interpolation weight is rounded; rank and complementary numerator were computed exactly"
)]
fn interpolate_rational<T: RealField>(lower: T, upper: T, remainder: u64, denominator: u64) -> T {
    let complement = denominator - remainder;
    if remainder == complement {
        return midpoint(lower, upper);
    }
    if lower == upper {
        return lower;
    }
    if let Some(value) = interpolate_low_binade(lower, upper, remainder, denominator) {
        return value;
    }
    // Widen narrower formats before forming interpolation weights. Rounding a
    // coefficient first in binary32 can magnify its error near cancellation.
    // Preserve native arithmetic for f64 and any future wider RealField.
    if T::EPSILON > T::from_f64(f64::EPSILON) {
        return T::from_f64(interpolate_rational(
            lower.to_f64(),
            upper.to_f64(),
            remainder,
            denominator,
        ));
    }
    // Convert the smaller weight, never `1 - rounded_near_one_weight`.
    // Otherwise (d-1)/d can erase the entire contribution of the other end.
    let near_upper = remainder > complement;
    let imbalance = remainder.abs_diff(complement);
    if imbalance <= denominator / 2 {
        // Around the midpoint, two independently rounded near-half weights
        // can both become 1/2, erasing a representable cancellation residual.
        // Keep the signed imbalance exact before converting its magnitude.
        let weight = T::from_f64(imbalance as f64 / denominator as f64);
        let signed_weight = if near_upper { weight } else { -weight };
        return interpolate_centered(lower, upper, signed_weight);
    }
    let small = remainder.min(complement) as f64 / denominator as f64;
    interpolate_near(lower, upper, T::from_f64(small), near_upper)
}

// In the lowest normal binade and the subnormal range, every endpoint is an
// integer multiple of the minimum subnormal. Both endpoint integers have at
// most 53 magnitude bits for the supported binary formats.
#[expect(
    clippy::cast_possible_truncation,
    reason = "scaled low-binade IEEE endpoints are exact signed integers with at most 53 magnitude bits"
)]
fn low_binade_units<T: RealField>(lower: T, upper: T) -> Option<(i64, i64, i32)> {
    let maximum_exponent = T::max_value().binary_exponent().expect("finite maximum");
    let minimum_normal_exponent = 1 - maximum_exponent;
    let magnitude = lower.abs().max_scalar(upper.abs());
    if magnitude.binary_exponent().expect("distinct endpoints") > minimum_normal_exponent {
        return None;
    }
    let minimum_exponent =
        minimum_normal_exponent + T::EPSILON.binary_exponent().expect("positive epsilon");
    let lower_units = lower.scale_binary(-minimum_exponent).to_f64() as i64;
    let upper_units = upper.scale_binary(-minimum_exponent).to_f64() as i64;
    Some((lower_units, upper_units, minimum_exponent))
}

// The u64-weighted endpoint sum fits signed i128. Decide ties to even before
// converting back, so a value immediately above half a subnormal unit cannot
// first round to half and then incorrectly round again to zero.
fn interpolate_low_binade<T: RealField>(
    lower: T,
    upper: T,
    remainder: u64,
    denominator: u64,
) -> Option<T> {
    let (lower_units, upper_units, minimum_exponent) = low_binade_units(lower, upper)?;
    let numerator = i128::from(lower_units) * i128::from(denominator - remainder)
        + i128::from(upper_units) * i128::from(remainder);
    let divisor = i128::from(denominator);
    let quotient = numerator.div_euclid(divisor);
    let residual = numerator.rem_euclid(divisor);
    let round_up = residual * 2 > divisor || (residual * 2 == divisor && quotient % 2 != 0);
    let rounded = quotient + i128::from(round_up);
    if rounded == 0 && numerator < 0 {
        return Some(-T::ZERO);
    }
    let units = i64::try_from(rounded).expect("rounded units lie between the endpoint integers");
    Some(T::from_integer(units).scale_binary(minimum_exponent))
}

// An exact binary fraction can need a denominator as large as 2^1074. Its
// 53-bit significand times the nonnegative endpoint difference still fits
// u128 (at most 107 bits). Dividing that contribution by a power of two avoids
// constructing the enormous denominator or rounding a normalized product.
fn interpolate_binary_low_binade<T: RealField>(lower: T, upper: T, fraction: f64) -> Option<T> {
    let (lower_units, upper_units, minimum_exponent) = low_binade_units(lower, upper)?;
    let (significand, shift) = binary_parts(fraction);
    let span = u128::try_from(i128::from(upper_units) - i128::from(lower_units))
        .expect("nondecreasing finite endpoints");
    let product = span * u128::from(significand);
    let (whole, residual, half) = if shift >= 128 {
        (0, 0, 1)
    } else if shift == 0 {
        (product, 0, 1)
    } else {
        (
            product >> shift,
            product & ((1_u128 << shift) - 1),
            1_u128 << (shift - 1),
        )
    };
    let floor = i128::from(lower_units)
        + i128::try_from(whole).expect("binary interpolation is bounded by the endpoints");
    let round_up = residual > half || (residual == half && floor % 2 != 0);
    let rounded = floor + i128::from(round_up);
    if rounded == 0 && floor < 0 {
        return Some(-T::ZERO);
    }
    let units = i64::try_from(rounded).expect("rounded units lie between the endpoint integers");
    Some(T::from_integer(units).scale_binary(minimum_exponent))
}

fn interpolate_fraction<T: RealField>(lower: T, upper: T, fraction: f64) -> T {
    if let Some(exact) = binary_ratio(fraction) {
        return interpolate_rational(lower, upper, exact.numerator, exact.denominator.get());
    }
    if lower == upper {
        return lower;
    }
    if let Some(value) = interpolate_binary_low_binade(lower, upper, fraction) {
        return value;
    }
    // A reduced denominator larger than u64 with a 53-bit significand implies
    // a fraction below 2^-11, so the lower endpoint is always nearer. Keep
    // binary64 intermediates: this weight itself may not fit binary32 although
    // its product with the data does.
    T::from_f64(interpolate_near(
        lower.to_f64(),
        upper.to_f64(),
        fraction,
        false,
    ))
}

fn interpolate_centered<T: RealField>(lower: T, upper: T, signed_weight: T) -> T {
    if lower == upper {
        return lower;
    }
    let magnitude = lower.abs().max_scalar(upper.abs());
    let exponent = magnitude
        .binary_exponent()
        .expect("nonzero finite magnitude");
    let scale = exponent.min(0);
    let scaled_lower = lower.scale_binary(-scale);
    let scaled_upper = upper.scale_binary(-scale);
    let center = midpoint(scaled_lower, scaled_upper);
    let half_span = midpoint(-scaled_lower, scaled_upper);
    half_span
        .scalar_fmadd(signed_weight, center)
        .scale_binary(scale)
        .clamp(lower, upper)
}

fn interpolate_near<T: RealField>(lower: T, upper: T, small: T, near_upper: bool) -> T {
    if lower == upper {
        return lower;
    }
    // Normalize small observations before interpolation, then round back once.
    // Direct multiplication of a subnormal difference can round to zero before
    // adding it to a nonzero endpoint (e.g. [1,3] ulps at weight 1/4).
    let magnitude = lower.abs().max_scalar(upper.abs());
    let exponent = magnitude
        .binary_exponent()
        .expect("nonzero finite magnitude");
    if exponent < 0 {
        return interpolate_near_normalized(
            lower.scale_binary(-exponent),
            upper.scale_binary(-exponent),
            small,
            near_upper,
        )
        .scale_binary(exponent)
        .clamp(lower, upper);
    }
    interpolate_near_normalized(lower, upper, small, near_upper).clamp(lower, upper)
}

fn interpolate_near_normalized<T: RealField>(lower: T, upper: T, small: T, near_upper: bool) -> T {
    let difference = upper - lower;
    if difference.is_finite() {
        if near_upper {
            difference.scalar_fmadd(-small, upper)
        } else {
            difference.scalar_fmadd(small, lower)
        }
    } else if near_upper {
        // Overflowing spans necessarily straddle zero. Each weighted term is
        // finite and their sum cannot overflow because their signs differ.
        lower * small + upper * (T::ONE - small)
    } else {
        lower * (T::ONE - small) + upper * small
    }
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
