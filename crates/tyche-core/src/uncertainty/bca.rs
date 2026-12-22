//! Bias-corrected and accelerated (`BCa`) bootstrap intervals.

use eunomia::RealField;

use super::{BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy};
use crate::distribution::normal::{standard_normal_cdf, standard_normal_quantile};
use crate::statistics::{SortedSample, count_as, sample_shape};

/// A `BCa` confidence interval and the adjustment that produced it.
///
/// The endpoints are in the replicate scalar type; the diagnostics are the
/// binary64 values the adjustment was computed with.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct BcaInterval<T> {
    interval: BootstrapConfidenceInterval<T>,
    bias_correction: f64,
    acceleration: f64,
    adjusted_probabilities: [f64; 2],
}

impl<T: Copy> BcaInterval<T> {
    /// The confidence interval, from type-1 empirical endpoints.
    pub const fn interval(self) -> BootstrapConfidenceInterval<T> {
        self.interval
    }

    /// Bias correction `z0`: the normal quantile of the midrank proportion
    /// of replicates below the estimate.
    #[must_use]
    pub const fn bias_correction(self) -> f64 {
        self.bias_correction
    }

    /// Acceleration `a` from the leave-one-out jackknife estimates.
    #[must_use]
    pub const fn acceleration(self) -> f64 {
        self.acceleration
    }

    /// Adjusted lower and upper probabilities whose type-1 ranks give the
    /// endpoints. With no adjustment these are the policy's tail
    /// probabilities, rounded to binary64 for display only.
    #[must_use]
    pub const fn adjusted_probabilities(self) -> [f64; 2] {
        self.adjusted_probabilities
    }
}

impl BootstrapIntervalPolicy {
    /// Bias-corrected and accelerated interval (Efron 1987) from sorted
    /// bootstrap statistics and one leave-one-out jackknife statistic per
    /// original observation.
    ///
    /// Ties at the estimate count half toward the bias probability. The
    /// acceleration is `-g / (6 sqrt(n))` for the population skewness `g`
    /// of the `n` jackknife statistics, which equals the usual
    /// `sum(d^3) / (6 (sum d^2)^(3/2))`. Each nominal normal quantile `z`
    /// maps to `Phi(z0 + (z0 + z) / (1 - a (z0 + z)))`; the endpoints are
    /// type-1 ranks of those binary64 probabilities, computed exactly from
    /// their bits. When both corrections are exactly zero the policy's exact
    /// rational ranks are kept, so the result equals [`Self::percentile`].
    /// The normal distribution and quantile functions are those of
    /// [`Normal`](crate::Normal): Eunomia's `erfc` on a double-word argument
    /// and `erfc_inv`, within two binary64 ulps. The caller owns the estimator,
    /// resampling design and jackknife; nominal coverage is not guaranteed.
    ///
    /// # Errors
    /// Rejects invalid replicates, a nonfinite estimate, fewer than three
    /// jackknife statistics, jackknife statistics without a defined
    /// skewness, a bias probability of zero or one, and adjustments that
    /// cross the pole, saturate a probability or reverse the endpoints.
    pub fn bca<T: RealField>(
        self,
        estimate: T,
        sorted_replicates: &[T],
        jackknife: &[T],
    ) -> Result<BcaInterval<T>, BootstrapIntervalError> {
        if !estimate.is_finite() {
            return Err(BootstrapIntervalError::NonFiniteEstimate);
        }
        let sample =
            SortedSample::new(sorted_replicates).map_err(BootstrapIntervalError::Replicates)?;
        if jackknife.len() < 3 {
            return Err(BootstrapIntervalError::InsufficientJackknife);
        }
        let skewness = sample_shape(jackknife)
            .map_err(BootstrapIntervalError::Jackknife)?
            .skewness()
            .to_f64();
        let below = sorted_replicates.partition_point(|&value| value < estimate);
        let at_or_below = sorted_replicates.partition_point(|&value| value <= estimate);
        let adjustment = self.adjust(
            below,
            at_or_below,
            sorted_replicates.len(),
            jackknife.len(),
            skewness,
        )?;
        let interval = match adjustment.ranks {
            Ranks::Rational => BootstrapConfidenceInterval::from_endpoints(
                sample.empirical_quantile(self.lower),
                sample.empirical_quantile(self.upper),
            ),
            Ranks::Binary => BootstrapConfidenceInterval::from_endpoints(
                sample.empirical_quantile_binary(adjustment.probabilities[0]),
                sample.empirical_quantile_binary(adjustment.probabilities[1]),
            ),
        };
        Ok(BcaInterval {
            interval,
            bias_correction: adjustment.bias_correction,
            acceleration: adjustment.acceleration,
            adjusted_probabilities: adjustment.probabilities,
        })
    }

    // Scalar-independent binary64 core, shared by every replicate type.
    fn adjust(
        self,
        below: usize,
        at_or_below: usize,
        total: usize,
        jackknife: usize,
        skewness: f64,
    ) -> Result<Adjustment, BootstrapIntervalError> {
        let count =
            |value: usize| count_as::<f64>(u64::try_from(value).expect("supported pointer width"));
        let acceleration =
            -skewness / (6.0 * <f64 as eunomia::NumericElement>::sqrt(count(jackknife)));
        let bias_probability = f64::midpoint(count(below), count(at_or_below)) / count(total);
        if !(0.0 < bias_probability && bias_probability < 1.0) {
            return Err(BootstrapIntervalError::DegenerateBias);
        }
        if !acceleration.is_finite() {
            return Err(BootstrapIntervalError::SingularAdjustment);
        }
        let bias_correction = standard_normal_quantile(bias_probability);
        let tail = self.lower.to_binary64();
        let upper_tail = self.upper.to_binary64();
        if bias_correction == 0.0 && acceleration == 0.0 {
            if !(tail < upper_tail && upper_tail < 1.0) {
                return Err(BootstrapIntervalError::SingularAdjustment);
            }
            return Ok(Adjustment {
                ranks: Ranks::Rational,
                bias_correction,
                acceleration,
                probabilities: [tail, upper_tail],
            });
        }
        let z = standard_normal_quantile(tail);
        let lower = adjusted_probability(bias_correction, acceleration, z)?;
        let upper = adjusted_probability(bias_correction, acceleration, -z)?;
        if lower >= upper {
            return Err(BootstrapIntervalError::SingularAdjustment);
        }
        Ok(Adjustment {
            ranks: Ranks::Binary,
            bias_correction,
            acceleration,
            probabilities: [lower, upper],
        })
    }
}

enum Ranks {
    Rational,
    Binary,
}

struct Adjustment {
    ranks: Ranks,
    bias_correction: f64,
    acceleration: f64,
    probabilities: [f64; 2],
}

fn adjusted_probability(
    bias: f64,
    acceleration: f64,
    quantile: f64,
) -> Result<f64, BootstrapIntervalError> {
    let sum = bias + quantile;
    let denominator = 1.0 - acceleration * sum;
    if !denominator.is_finite() || denominator <= 0.0 {
        return Err(BootstrapIntervalError::SingularAdjustment);
    }
    let result = standard_normal_cdf(bias + sum / denominator);
    if 0.0 < result && result < 1.0 {
        Ok(result)
    } else {
        Err(BootstrapIntervalError::SingularAdjustment)
    }
}
