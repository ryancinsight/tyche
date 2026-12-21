//! Checked streaming covariance for fixed-width observations.

mod reliability;
pub use reliability::{ReliabilityCovariance, ReliabilityError, ReliabilityMoments};

use super::{InsufficientSamples, VariancePolicy, count_as, mean::translated_mean_step};
use core::{fmt, num::NonZeroU64};
use eunomia::RealField;

/// Failure of a covariance operation. Failed updates and merges leave state unchanged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CovarianceError {
    /// An observation must have at least one coordinate.
    EmptyDimension,
    /// A supplied observation coordinate is not finite.
    NonFiniteObservation {
        /// Zero-based coordinate.
        coordinate: usize,
    },
    /// The observation count cannot be represented in u64.
    CountOverflow,
    /// An intermediate or result cannot be represented in the selected scalar.
    Unrepresentable,
    /// A requested statistic has too few observations.
    InsufficientSamples(InsufficientSamples),
    /// Correlation requires positive variance in both coordinates.
    UndefinedCorrelation,
    /// A requested coordinate is outside the observation width.
    IndexOutOfBounds,
}

impl fmt::Display for CovarianceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyDimension => {
                formatter.write_str("covariance requires a nonempty observation")
            }
            Self::NonFiniteObservation { coordinate } => {
                write!(
                    formatter,
                    "nonfinite observation at coordinate {coordinate}"
                )
            }
            Self::CountOverflow => formatter.write_str("covariance count overflow"),
            Self::Unrepresentable => formatter.write_str("covariance arithmetic out of range"),
            Self::InsufficientSamples(error) => fmt::Display::fmt(error, formatter),
            Self::UndefinedCorrelation => {
                formatter.write_str("correlation requires positive variance")
            }
            Self::IndexOutOfBounds => formatter.write_str("covariance coordinate out of bounds"),
        }
    }
}

impl core::error::Error for CovarianceError {}

/// Online mean vector and symmetric centered cross-products.
///
/// Uses a rank-one Welford/Chan recurrence, never subtracting raw second
/// moments from squared means. State and transactional scratch are O(N²);
/// updates allocate no heap memory. The accumulator is intended for small,
/// fixed-width observations, not arbitrary-size dense matrices. Means use
/// a translated origin to retain small variations on a large common offset.
/// The origin is recentered exactly after substantial cancellation of
/// comparable opposite-sign magnitudes; merged groups share the same step.
///
/// Observation counts use the shared statistics conversion. Arithmetic is
/// performed in T; ill-conditioned data can lose precision. This contract
/// rejects nonfinite intermediates and nonzero rank-one terms that round to
/// zero, rather than silently returning a corrupted estimate. It does not
/// promise to recover results when the centered sums themselves exceed T's
/// range, nor guarantee bitwise equality across partition order. A difference
/// between origins or a translated mean that exceeds T's range is rejected.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Covariance<T, const N: usize> {
    count: u64,
    origin: [T; N],
    mean_offset: [T; N],
    sums: [[T; N]; N],
}

impl<T: RealField, const N: usize> Default for Covariance<T, N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField, const N: usize> Covariance<T, N> {
    /// Construct an empty accumulator.
    pub fn new() -> Self {
        Self {
            count: 0,
            origin: [T::ZERO; N],
            mean_offset: [T::ZERO; N],
            sums: [[T::ZERO; N]; N],
        }
    }

    /// Number of accepted observations.
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.count
    }

    /// Add one paired observation.
    ///
    /// # Errors
    ///
    /// Rejects empty width, nonfinite input, count overflow or unrepresentable
    /// arithmetic. The previous accumulator remains unchanged on failure.
    pub fn update(&mut self, observation: &[T; N]) -> Result<(), CovarianceError> {
        self.update_frequency(observation, NonZeroU64::MIN)
    }

    /// Add a finite observation repeated a positive integer number of times.
    ///
    /// Frequency weights represent literal multiplicity, not reliability or
    /// importance weights. The count and variance denominators use the sum
    /// of frequencies; rounding may differ from repeated individual updates.
    /// A compressed group has zero internal centered products. Combining it
    /// uses the same rank-one recurrence as ordinary observations and merges,
    /// with work independent of the frequency and no heap allocation.
    ///
    /// # Errors
    /// Rejects empty width, nonfinite input, count overflow or unrepresentable
    /// arithmetic. The previous accumulator remains unchanged on failure.
    pub fn update_frequency(
        &mut self,
        observation: &[T; N],
        frequency: NonZeroU64,
    ) -> Result<(), CovarianceError> {
        if N == 0 {
            return Err(CovarianceError::EmptyDimension);
        }
        for (coordinate, value) in observation.iter().enumerate() {
            if !value.is_finite() {
                return Err(CovarianceError::NonFiniteObservation { coordinate });
            }
        }
        if self.count == 0 {
            self.count = frequency.get();
            self.origin = *observation;
            return Ok(());
        }
        // Identical observations have zero offsets and centered products.
        // No N-by-N zero matrix is needed to feed the shared recurrence.
        self.combine(frequency.get(), observation, &[T::ZERO; N], |_, _| T::ZERO)
    }

    /// Merge another accumulator with Chan's centered-product identity.
    ///
    /// # Errors
    ///
    /// Rejects count overflow or unrepresentable arithmetic; no state changes
    /// are committed until every coordinate and cross-product is valid.
    pub fn merge(&mut self, other: Self) -> Result<(), CovarianceError> {
        if other.count == 0 {
            return Ok(());
        }
        if self.count == 0 {
            *self = other;
            return Ok(());
        }
        self.combine(
            other.count,
            &other.origin,
            &other.mean_offset,
            |row, col| other.sums[row][col],
        )
    }

    // Statically dispatched access to the right-hand cross-products lets
    // singleton updates and partition merges share exactly one recurrence.
    fn combine(
        &mut self,
        other_count: u64,
        other_origin: &[T; N],
        other_mean_offset: &[T; N],
        other_sum: impl Fn(usize, usize) -> T,
    ) -> Result<(), CovarianceError> {
        let combined = self
            .count
            .checked_add(other_count)
            .ok_or(CovarianceError::CountOverflow)?;
        let ratio = count_as::<T>(other_count) / count_as::<T>(combined);
        let weight = count_as::<T>(self.count) * ratio;
        self.combine_weighted(
            combined,
            (ratio, weight),
            other_origin,
            other_mean_offset,
            other_sum,
        )
    }

    // Count and real-weight policies determine the group coefficients; the
    // translated centered-product arithmetic has exactly one owner.
    fn combine_weighted(
        &mut self,
        combined: u64,
        coefficients: (T, T),
        other_origin: &[T; N],
        other_mean_offset: &[T; N],
        other_sum: impl Fn(usize, usize) -> T,
    ) -> Result<(), CovarianceError> {
        let (ratio, weight) = coefficients;
        let mut origin = self.origin;
        let mut mean_offset = self.mean_offset;
        let mut delta = [T::ZERO; N];
        for (coordinate, difference) in delta.iter_mut().enumerate() {
            (*difference, origin[coordinate], mean_offset[coordinate]) = translated_mean_step(
                self.origin[coordinate],
                self.mean_offset[coordinate],
                other_origin[coordinate],
                other_mean_offset[coordinate],
                ratio,
            )?;
        }
        if direct_products(&delta, weight) {
            self.stage_direct(&delta, weight, &other_sum)?;
        } else {
            self.scaled_sums(&delta, weight, &other_sum)?;
        }
        self.origin = origin;
        self.mean_offset = mean_offset;
        self.count = combined;
        Ok(())
    }

    // The centered-product update term by term through `scaled_product`,
    // on a copy that is committed only when every value is finite.
    fn scaled_sums(
        &mut self,
        delta: &[T; N],
        weight: T,
        other_sum: &impl Fn(usize, usize) -> T,
    ) -> Result<(), CovarianceError> {
        let mut sums = self.sums;
        for (row, &left) in delta.iter().enumerate() {
            for (col, &right) in delta.iter().enumerate().skip(row) {
                let increment = scaled_product(left, right, weight)?;
                let value = (self.sums[row][col] + other_sum(row, col)) + increment;
                if !value.is_finite() {
                    return Err(CovarianceError::Unrepresentable);
                }
                sums[row][col] = value;
                sums[col][row] = value;
            }
        }
        self.sums = sums;
        Ok(())
    }

    // The centered-product update when every rank-one term takes
    // `scaled_product`'s direct branch (see `direct_products`), with the same
    // arithmetic, `(sum + other) + (l r) w`, and no copy of the accumulator.
    // The old matrix is symmetric, so its strict lower triangle is a spare
    // copy of the upper: new off-diagonal values are staged there and new
    // diagonal values in a small array while the upper triangle is read. If
    // every value is finite the stage is mirrored up; otherwise the lower
    // triangle is restored from the untouched upper one.
    fn stage_direct(
        &mut self,
        delta: &[T; N],
        weight: T,
        other_sum: &impl Fn(usize, usize) -> T,
    ) -> Result<(), CovarianceError> {
        let term = |left: T, right: T| {
            let product = (left * right) * weight;
            if left == T::ZERO || right == T::ZERO {
                T::ZERO
            } else {
                product
            }
        };
        let mut diagonal = [T::ZERO; N];
        let mut finite = true;
        for (row, &left) in delta.iter().enumerate() {
            let value = (self.sums[row][row] + other_sum(row, row)) + term(left, left);
            finite &= value.is_finite();
            diagonal[row] = value;
            for (col, &right) in delta.iter().enumerate().skip(row + 1) {
                let value = (self.sums[row][col] + other_sum(row, col)) + term(left, right);
                finite &= value.is_finite();
                self.sums[col][row] = value;
            }
        }
        if finite {
            for (row, value) in diagonal.into_iter().enumerate() {
                self.sums[row][row] = value;
                for col in row + 1..N {
                    self.sums[row][col] = self.sums[col][row];
                }
            }
            Ok(())
        } else {
            for row in 0..N {
                for col in row + 1..N {
                    self.sums[col][row] = self.sums[row][col];
                }
            }
            Err(CovarianceError::Unrepresentable)
        }
    }

    /// Return the arithmetic mean vector.
    ///
    /// # Errors
    ///
    /// Rejects an empty accumulator.
    pub fn mean(&self) -> Result<[T; N], CovarianceError> {
        if self.count == 0 {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(1, 0),
            ));
        }
        Ok(core::array::from_fn(|coordinate| {
            self.origin[coordinate] + self.mean_offset[coordinate]
        }))
    }

    /// Return centered cross-products, before applying a denominator.
    #[must_use]
    pub const fn centered_products(&self) -> &[[T; N]; N] {
        &self.sums
    }

    /// Return the covariance matrix under the selected denominator policy.
    ///
    /// Population and sample policies divide each entry by n and n-1,
    /// respectively. Diagonal entries are variances.
    ///
    /// # Errors
    ///
    /// Rejects an undefined denominator or unrepresentable result.
    pub fn covariance<P: VariancePolicy<T>>(&self) -> Result<[[T; N]; N], CovarianceError> {
        if N == 0 {
            return Err(CovarianceError::EmptyDimension);
        }
        if self.count < P::MINIMUM_SAMPLES {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(P::MINIMUM_SAMPLES, self.count),
            ));
        }
        let mut result = [[T::ZERO; N]; N];
        for (row, products) in self.sums.iter().enumerate() {
            for (col, &product) in products.iter().enumerate().skip(row) {
                let value = P::variance(self.count, product)
                    .map_err(CovarianceError::InsufficientSamples)?;
                if !value.is_finite() || (value == T::ZERO && product != T::ZERO) {
                    return Err(CovarianceError::Unrepresentable);
                }
                result[row][col] = value;
                result[col][row] = value;
            }
        }
        Ok(result)
    }

    /// Signed Pearson correlation between two coordinates.
    ///
    /// Uses power-of-two scaling instead of multiplying the raw variances or
    /// squaring the covariance. The exact correlation of the accumulated data
    /// lies in `[-1, 1]` (Cauchy-Schwarz), so a finite rounded quotient beyond
    /// that interval can only come from roundoff in the centered sums or the
    /// final division, and is clamped to `-1` or `1`. Exactly linear data
    /// therefore returns `±1`, matching `NumPy` `corrcoef` and the unit-interval
    /// clamp of [`CorrelationScreening`](crate::CorrelationScreening).
    ///
    /// # Errors
    ///
    /// Rejects an invalid index, fewer than two observations, a constant
    /// coordinate, or a nonzero correlation whose magnitude is below the
    /// selected scalar's range.
    pub fn pearson(&self, row: usize, col: usize) -> Result<T, CovarianceError> {
        if row >= N || col >= N {
            return Err(CovarianceError::IndexOutOfBounds);
        }
        if self.count < 2 {
            return Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(2, self.count),
            ));
        }
        let left = self.sums[row][row];
        let right = self.sums[col][col];
        if left <= T::ZERO || right <= T::ZERO {
            return Err(CovarianceError::UndefinedCorrelation);
        }
        let cross = self.sums[row][col];
        if cross == T::ZERO {
            return Ok(T::ZERO);
        }
        if row == col {
            return Ok(T::ONE);
        }
        let (Some(a), Some(b), Some(c)) = (
            left.binary_exponent(),
            right.binary_exponent(),
            cross.binary_exponent(),
        ) else {
            return Err(CovarianceError::Unrepresentable);
        };
        let total = a + b;
        let mantissa =
            (left.scale_binary(-a) * right.scale_binary(-b)).scale_binary(total.rem_euclid(2));
        let result =
            (cross.scale_binary(-c) / mantissa.sqrt()).scale_binary(c - total.div_euclid(2));
        if !result.is_finite() || result == T::ZERO {
            return Err(CovarianceError::Unrepresentable);
        }
        Ok(result.clamp(-T::ONE, T::ONE))
    }
}

// Whether every rank-one term `(l r) w` with nonzero `l` and `r` takes
// `scaled_product`'s direct branch: a finite product at least `ε` in
// magnitude whose scaled value is finite and nonzero. Rounded
// multiplication is monotone in the magnitudes, so with `m` and `M` the
// least and greatest nonzero `|delta|`, every product lies between
// `fl(m m)` and `fl(M M)` and every scaled value between `fl(fl(m m)|w|)`
// and `fl(fl(M M)|w|)`; checking the four ends decides all `N²` terms in
// `O(N)`.
fn direct_products<T: RealField, const N: usize>(delta: &[T; N], weight: T) -> bool {
    let mut least = T::infinity();
    let mut most = T::ZERO;
    for magnitude in delta.iter().map(|value| value.abs()) {
        if magnitude != T::ZERO {
            least = least.min(magnitude);
            most = most.max(magnitude);
        }
    }
    if most == T::ZERO {
        return true;
    }
    let weight = weight.abs();
    let (small, large) = (least * least, most * most);
    // `large` is finite whenever `large * |w|` is (`|w|` is nonzero once
    // `small * |w|` is), but both are kept to mirror `scaled_product`.
    small >= T::EPSILON
        && (small * weight) != T::ZERO
        && large.is_finite()
        && (large * weight).is_finite()
}

// The ordinary path avoids extra exponent work. For very small or overflowing
// products, combine normalized mantissas and exponents before rounding back
// to the native scalar. Nonzero results below the representable range fail.
pub(super) fn scaled_product<T: RealField>(
    left: T,
    right: T,
    weight: T,
) -> Result<T, CovarianceError> {
    if left == T::ZERO || right == T::ZERO {
        return Ok(T::ZERO);
    }
    let product = left * right;
    let value = product * weight;
    if product.is_finite() && product.abs() >= T::EPSILON && value.is_finite() && value != T::ZERO {
        return Ok(value);
    }
    let (Some(a), Some(b), Some(c)) = (
        left.binary_exponent(),
        right.binary_exponent(),
        weight.binary_exponent(),
    ) else {
        return Err(CovarianceError::Unrepresentable);
    };
    let result = (left.scale_binary(-a) * right.scale_binary(-b) * weight.scale_binary(-c))
        .scale_binary(a + b + c);
    if result.is_finite() && result != T::ZERO {
        Ok(result)
    } else {
        Err(CovarianceError::Unrepresentable)
    }
}

#[cfg(test)]
mod tests {
    use super::{Covariance, CovarianceError, direct_products};

    // The staged update must equal the term-by-term scaled update bit for
    // bit whenever `direct_products` admits it, and fail without changing
    // anything when a value overflows.
    fn staged_matches_scaled<const N: usize>(rows: &[[f64; N]], weight: f64) {
        let mut staged = Covariance::<f64, N>::new();
        let mut scaled = staged;
        staged.origin = rows[0];
        scaled.origin = rows[0];
        for row in &rows[1..] {
            let delta: [f64; N] = core::array::from_fn(|i| row[i] - staged.origin[i]);
            let zero = |_: usize, _: usize| 0.0;
            if !direct_products(&delta, weight) {
                continue;
            }
            let before = staged;
            let first = staged.stage_direct(&delta, weight, &zero);
            let second = scaled.scaled_sums(&delta, weight, &zero);
            assert_eq!(first, second);
            if first.is_err() {
                assert_eq!(staged, before);
            }
            for (a, b) in staged
                .sums
                .iter()
                .flatten()
                .zip(scaled.sums.iter().flatten())
            {
                assert_eq!(a.to_bits(), b.to_bits());
            }
        }
    }

    fn values(seed: u64, count: usize, scale: f64) -> impl Iterator<Item = f64> {
        let mut state = seed;
        (0..count).map(move |_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            #[expect(clippy::cast_precision_loss, reason = "test data")]
            let unit = (z >> 11) as f64 / 9_007_199_254_740_992.0;
            let exponent = ((z & 0x3f) as i32) - 32;
            let value = (unit - 0.5) * scale * 2.0_f64.powi(exponent);
            if z & 0x700 == 0 { 0.0 } else { value }
        })
    }

    #[test]
    fn staged_update_equals_scaled_update() {
        for seed in 0..64 {
            let data: alloc::vec::Vec<f64> = values(seed, 4 * 200, 1.0).collect();
            let rows: alloc::vec::Vec<[f64; 4]> = data
                .chunks_exact(4)
                .map(|c| [c[0], c[1], c[2], c[3]])
                .collect();
            staged_matches_scaled(&rows, 0.75);
            let huge: alloc::vec::Vec<[f64; 4]> =
                rows.iter().map(|r| r.map(|v| v * 1e150)).collect();
            staged_matches_scaled(&huge, 0.75);
        }
    }

    // Every update, admitted or not, must give the same result through
    // the dispatch as through the term-by-term path, across the whole
    // exponent range and extreme weights, where the admission guards decide.
    macro_rules! dispatch_matches_scaled {
        ($t:ty, $name:ident, $exponents:expr, $weights:expr) => {
            #[test]
            fn $name() {
                let weights: &[$t] = &$weights;
                let mut state = 0x1234_5678_u64;
                let mut next = move || {
                    state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
                    let mut z = state;
                    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                    z ^ (z >> 31)
                };
                let (low, span): (i32, u64) = $exponents;
                let mut fast = Covariance::<$t, 3>::new();
                let mut slow = fast;
                for step in 0..100_000_u64 {
                    let weight = weights[usize::try_from(step % weights.len() as u64).unwrap()];
                    let delta: [$t; 3] = core::array::from_fn(|_| {
                        let z = next();
                        if z.trailing_zeros() >= 3 {
                            return 0.0;
                        }
                        #[expect(clippy::cast_precision_loss, reason = "test data")]
                        let unit = 1.0 + ((z >> 12) & 0xff_ffff) as $t / 16_777_216.0;
                        let exponent = low + i32::try_from((z >> 40) % span).unwrap();
                        let sign = if z & 8 == 0 { 1.0 } else { -1.0 };
                        sign * unit * (2.0 as $t).powi(exponent)
                    });
                    let zero = |_: usize, _: usize| 0.0;
                    let before = (fast, slow);
                    let first = if direct_products(&delta, weight) {
                        fast.stage_direct(&delta, weight, &zero)
                    } else {
                        fast.scaled_sums(&delta, weight, &zero)
                    };
                    let second = slow.scaled_sums(&delta, weight, &zero);
                    assert_eq!(first, second, "step {step}");
                    for (a, b) in fast.sums.iter().flatten().zip(slow.sums.iter().flatten()) {
                        assert_eq!(a.to_bits(), b.to_bits(), "step {step}");
                    }
                    if first.is_err() {
                        assert_eq!((fast, slow), before);
                    }
                    // Keep the sums from saturating so later steps stay live.
                    if step % 64 == 63 {
                        fast.sums = [[0.0; 3]; 3];
                        slow.sums = [[0.0; 3]; 3];
                    }
                }
            }
        };
    }

    dispatch_matches_scaled!(
        f64,
        dispatch_matches_scaled_f64,
        (-1000, 2000),
        [0.5, 0.75, 1e-300, 1e-310, 5e-324, 3.0, 1e10, 1e200]
    );
    dispatch_matches_scaled!(
        f32,
        dispatch_matches_scaled_f32,
        (-140, 270),
        [0.5, 0.75, 1e-30, 1e-40, 1e-45, 3.0, 1e10, 1e30]
    );

    #[test]
    fn a_term_that_rounds_to_zero_is_refused() {
        let mut accumulator = Covariance::<f64, 2>::new();
        accumulator.update(&[0.0, 0.0]).expect("finite");
        let before = accumulator;
        assert_eq!(
            accumulator.update(&[1e-170, 1.0]),
            Err(CovarianceError::Unrepresentable)
        );
        assert_eq!(accumulator, before);
    }

    #[test]
    fn staged_overflow_is_transactional() {
        // Every rank-one product stays finite (|delta| < 1.3e154), so the
        // staged path runs, but the sums overflow after a few updates.
        let mut accumulator = Covariance::<f64, 2>::new();
        let mut failed = false;
        for step in 0..64 {
            let sign = if step % 2 == 0 { 1.0 } else { -1.0 };
            let row = [sign * 0.6e154, 1.0];
            let delta: [f64; 2] = core::array::from_fn(|i| {
                row[i] - (accumulator.origin[i] + accumulator.mean_offset[i])
            });
            let before = accumulator;
            match accumulator.update(&row) {
                Ok(()) => {}
                Err(error) => {
                    assert_eq!(error, CovarianceError::Unrepresentable);
                    assert!(step > 1 && direct_products(&delta, 0.5));
                    assert_eq!(accumulator, before);
                    failed = true;
                    break;
                }
            }
        }
        assert!(failed);
        accumulator
            .update(&[0.0, 2.0])
            .expect("a small step still fits");
    }
}
