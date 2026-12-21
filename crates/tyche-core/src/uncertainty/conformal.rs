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
    /// Sort caller scores and return `ceil((n+1)(1-alpha))`, capped at `n`.
    ///
    /// The cap returns the largest score when `alpha < 1/(n+1)`, where the
    /// finite-sample-valid quantile is `+∞`, so that case under-covers, and
    /// the rank is evaluated in `T`, which can round one rank high in
    /// binary32 (#217). [`Self::quantile_in_place`] reports the first case as
    /// [`ConformalQuantile::Unbounded`] and computes the rank exactly; this
    /// method keeps its 0.7 values and is planned for removal in 0.8.0.
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, or non-finite scores.
    pub fn calibrate_in_place(self, scores: &mut [T]) -> Result<T, ConformalError<T>> {
        self.sort_and_rank(scores)?;
        Ok(self.legacy_select_sorted(scores))
    }

    /// Sort caller scores and return the split-conformal quantile.
    ///
    /// The quantile is the order statistic of rank `k = ceil((n+1)(1-alpha))`,
    /// computed exactly in integers from the stored binary value of `alpha`
    /// (no rank rounds across an integer in binary32), or
    /// [`ConformalQuantile::Unbounded`] when `k > n`: then no finite score
    /// gives the advertised coverage of at least `1 - alpha`.
    ///
    /// A decimal `alpha` that binary64 stores slightly low, such as `0.3`,
    /// gives one rank higher than the decimal arithmetic when `(n+1)·alpha`
    /// is an integer (for `alpha = 0.3`, `n = 9`: rank 8, not 7). The
    /// selection is then one rank more conservative and still covers the
    /// stored `alpha`.
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, or non-finite scores.
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::uncertainty::{ConformalCalibrator, ConformalQuantile};
    ///
    /// let mut scores = [0.4, 0.1, 0.3, 0.2, 0.5, 0.6, 0.7, 0.8, 0.9];
    /// let cal = ConformalCalibrator::new(0.2_f64).unwrap();
    /// // k = ceil(10 · 0.8) = 8.
    /// assert_eq!(cal.quantile_in_place(&mut scores), Ok(ConformalQuantile::Finite(0.8)));
    /// // alpha = 0.05 < 1/10: k = 10 > 9.
    /// let strict = ConformalCalibrator::new(0.05_f64).unwrap();
    /// assert_eq!(strict.quantile_in_place(&mut scores), Ok(ConformalQuantile::Unbounded));
    /// ```
    pub fn quantile_in_place(
        self,
        scores: &mut [T],
    ) -> Result<ConformalQuantile<T>, ConformalError<T>> {
        let rank = self.sort_and_rank(scores)?;
        Ok(scores
            .get(rank - 1)
            .map_or(ConformalQuantile::Unbounded, |&score| {
                ConformalQuantile::Finite(score)
            }))
    }

    /// Return the split-conformal quantile from an already nondecreasing
    /// score slice, without allocation or mutation.
    ///
    /// The contract of [`Self::quantile_in_place`].
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, non-finite, or decreasing scores.
    pub fn quantile_sorted(self, scores: &[T]) -> Result<ConformalQuantile<T>, ConformalError<T>> {
        validate_sorted(scores)?;
        let rank = self.corrected_rank(scores.len());
        Ok(scores
            .get(rank - 1)
            .map_or(ConformalQuantile::Unbounded, |&score| {
                ConformalQuantile::Finite(score)
            }))
    }

    fn sort_and_rank(self, scores: &mut [T]) -> Result<usize, ConformalError<T>> {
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
        Ok(self.corrected_rank(scores.len()))
    }

    // The 0.7 capped selection, kept bit for bit: the rank is evaluated in
    // `T` arithmetic, so it follows the decimal intent of a typed `alpha` in
    // binary64 but can round one rank high in binary32 (#217). Superseded by
    // the exact rank of `quantile_*`.
    #[expect(
        clippy::cast_precision_loss,
        reason = "structural ranks are embedded into T before native-precision arithmetic"
    )]
    fn legacy_select_sorted(self, scores: &[T]) -> T {
        let corrected_rank =
            (T::from_f64((scores.len() + 1) as f64) * (T::ONE - self.miscoverage)).ceil();
        scores
            .iter()
            .enumerate()
            .find(|(index, _)| T::from_f64((index + 1) as f64) >= corrected_rank)
            .map_or_else(
                || {
                    scores
                        .last()
                        .copied()
                        .expect("invariant: score validation rejects empty slices")
                },
                |(_, &score)| score,
            )
    }

    // `ceil((n+1)(1-alpha)) = (n+1) - floor((n+1)·alpha)`, exactly: `alpha`
    // is the binary64 value `m·2^-s` (exact for every RealField format), and
    // `(n+1)·m` fits u128.
    fn corrected_rank(self, len: usize) -> usize {
        let bits = self.miscoverage.to_f64().to_bits();
        let exponent = (bits >> 52) & 0x7FF;
        let significand = (bits & ((1 << 52) - 1)) | (u64::from(exponent != 0) << 52);
        let shift = 1075 - exponent.max(1);
        let count = u128::try_from(len).expect("usize fits u128") + 1;
        let product = count * u128::from(significand);
        let floor = if shift >= 128 { 0 } else { product >> shift };
        usize::try_from(count - floor).expect("rank at most n + 1")
    }
    /// Return the corrected quantile from an already nondecreasing score slice.
    ///
    /// This borrowed form performs no allocation or mutation. It returns the
    /// order statistic of rank `ceil((n+1)(1-alpha))`, capped by the final
    /// score; see [`Self::calibrate_in_place`] for the under-coverage of the
    /// cap and [`Self::quantile_sorted`] for the uncapped form.
    ///
    /// # Errors
    ///
    /// Rejects empty, negative, non-finite, or decreasing scores.
    pub fn calibrate_sorted(self, scores: &[T]) -> Result<T, ConformalError<T>> {
        validate_sorted(scores)?;
        Ok(self.legacy_select_sorted(scores))
    }
    /// Form a symmetric interval.
    pub fn interval(self, prediction: T, radius: T) -> PredictionInterval<T> {
        PredictionInterval::new(prediction - radius, prediction + radius)
    }
}

/// Split-conformal score quantile.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConformalQuantile<T> {
    /// The order statistic of rank `ceil((n+1)(1-alpha)) <= n`.
    Finite(T),
    /// `ceil((n+1)(1-alpha)) > n`: the finite-sample-valid quantile is `+∞`,
    /// so the prediction set is unbounded.
    Unbounded,
}

impl<T: RealField> ConformalQuantile<T> {
    /// The quantile as a scalar, `+∞` when unbounded.
    #[must_use]
    pub fn radius(self) -> T {
        match self {
            Self::Finite(score) => score,
            Self::Unbounded => T::INFINITY,
        }
    }
}

fn validate_sorted<T: RealField>(scores: &[T]) -> Result<(), ConformalError<T>> {
    validate_scores(scores)?;
    for (index, pair) in scores.windows(2).enumerate() {
        if pair[1] < pair[0] {
            return Err(ConformalError::InvalidScore {
                index: index + 1,
                value: pair[1],
            });
        }
    }
    Ok(())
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
