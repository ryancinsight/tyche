//! Bias-corrected and accelerated bootstrap intervals in binary64.

use core::f64::consts::FRAC_1_SQRT_2;

use super::{BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy};
use crate::statistics::{SortedSample, count_as, sample_shape};

/// Binary64 `BCa` confidence interval and its adjustment diagnostics.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct BcaResult {
    /// Confidence interval using empirical inverse-CDF endpoints.
    pub interval: BootstrapConfidenceInterval<f64>,
    /// Normal quantile of the midrank bias probability.
    pub bias_correction: f64,
    /// Acceleration estimated from leave-one-out jackknife statistics.
    pub acceleration: f64,
    /// Adjusted lower and upper quantile probabilities.
    pub adjusted_probabilities: [f64; 2],
}

impl BootstrapIntervalPolicy {
    /// Bias-corrected and accelerated interval from sorted bootstrap statistics
    /// and one leave-one-out jackknife statistic per original observation.
    ///
    /// Binary64 only. Ties at the original estimate receive half weight.
    /// The acceleration uses the shared population skewness of the jackknife
    /// statistics with the opposite sign, divided by six times the square
    /// root of their count. Endpoint ranks use the exact binary64 adjusted
    /// probability, without interpolation. If both corrections are exactly zero,
    /// retain the original rational percentile ranks rather than rounding them.
    /// The caller owns the estimator,
    /// resampling design, exchangeability assumptions and jackknife generation.
    /// This method is not a finite-sample coverage guarantee.
    ///
    /// # Errors
    /// Rejects invalid replicate data, nonfinite estimates, fewer than three
    /// jackknife statistics, constant or unrepresentable jackknife shape,
    /// endpoint bias probabilities, and singular or saturated adjustments.
    ///
    /// # Panics
    /// Only on unsupported pointer widths greater than 64 bits, if a slice
    /// length cannot be represented as `u64`.
    pub fn bca(
        self,
        estimate: f64,
        sorted_replicates: &[f64],
        jackknife: &[f64],
    ) -> Result<BcaResult, BootstrapIntervalError> {
        if !estimate.is_finite() {
            return Err(BootstrapIntervalError::NonFiniteEstimate);
        }
        let sample =
            SortedSample::new(sorted_replicates).map_err(BootstrapIntervalError::Replicates)?;
        if jackknife.len() < 3 {
            return Err(BootstrapIntervalError::InsufficientJackknife);
        }
        let shape = sample_shape(jackknife).map_err(BootstrapIntervalError::Jackknife)?;
        let count =
            count_as::<f64>(u64::try_from(jackknife.len()).expect("supported pointer width"));
        let acceleration =
            -shape.skewness() / (6.0 * <f64 as eunomia::NumericElement>::sqrt(count));
        let below = sorted_replicates.partition_point(|&value| value < estimate);
        let at_or_below = sorted_replicates.partition_point(|&value| value <= estimate);
        let below = count_as::<f64>(u64::try_from(below).expect("supported pointer width"));
        let at_or_below =
            count_as::<f64>(u64::try_from(at_or_below).expect("supported pointer width"));
        let total = count_as::<f64>(
            u64::try_from(sorted_replicates.len()).expect("supported pointer width"),
        );
        let bias_probability = f64::midpoint(below, at_or_below) / total;
        if !(0.0 < bias_probability && bias_probability < 1.0) {
            return Err(BootstrapIntervalError::DegenerateBias);
        }
        let bias_correction = normal_quantile(bias_probability);
        let tail = self.lower.as_binary64();
        if bias_correction.to_bits() == 0 && acceleration.abs().to_bits() == 0 {
            let upper = self.upper.as_binary64();
            if !(tail < upper && upper < 1.0) {
                return Err(BootstrapIntervalError::SingularAdjustment);
            }
            return Ok(BcaResult {
                interval: BootstrapConfidenceInterval::from_endpoints(
                    sample.empirical_quantile(self.lower),
                    sample.empirical_quantile(self.upper),
                ),
                bias_correction,
                acceleration,
                adjusted_probabilities: [tail, upper],
            });
        }
        let z = normal_quantile(tail);
        let lower = adjusted_probability(bias_correction, acceleration, z)?;
        let upper = adjusted_probability(bias_correction, acceleration, -z)?;
        if lower >= upper {
            return Err(BootstrapIntervalError::SingularAdjustment);
        }
        let interval = BootstrapConfidenceInterval::from_endpoints(
            sample
                .binary64_quantile(lower)
                .map_err(BootstrapIntervalError::Replicates)?,
            sample
                .binary64_quantile(upper)
                .map_err(BootstrapIntervalError::Replicates)?,
        );
        Ok(BcaResult {
            interval,
            bias_correction,
            acceleration,
            adjusted_probabilities: [lower, upper],
        })
    }
}

fn normal_cdf(z: f64) -> f64 {
    0.5 * <f64 as eunomia::FloatElement>::erfc(-z * FRAC_1_SQRT_2)
}

// Bounded monotonic inversion of the provider's normal tail. Solve the
// smaller probability directly to avoid subtraction from one in the tail.
fn normal_quantile(probability: f64) -> f64 {
    if probability.to_bits() == 0.5_f64.to_bits() {
        return 0.0;
    }
    let tail = probability.min(1.0 - probability);
    let (mut low, mut high) = (0.0, 40.0);
    for _ in 0..80 {
        let mid = f64::midpoint(low, high);
        // Once rounding reaches either endpoint, every remaining iteration
        // retains that midpoint or collapses both bounds to it.
        if mid.to_bits() == low.to_bits() || mid.to_bits() == high.to_bits() {
            return if probability < 0.5 { -mid } else { mid };
        }
        if normal_cdf(-mid) > tail {
            low = mid;
        } else {
            high = mid;
        }
    }
    let magnitude = f64::midpoint(low, high);
    if probability < 0.5 {
        -magnitude
    } else {
        magnitude
    }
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
    let result = normal_cdf(bias + sum / denominator);
    if 0.0 < result && result < 1.0 {
        Ok(result)
    } else {
        Err(BootstrapIntervalError::SingularAdjustment)
    }
}

#[cfg(test)]
mod tests {
    use super::{normal_cdf, normal_quantile};

    // Frozen predecessor iteration law; equivalence witness, not a second
    // production quantile algorithm or an independent accuracy oracle.
    fn fixed_iteration(probability: f64) -> f64 {
        if probability.to_bits() == 0.5_f64.to_bits() {
            return 0.0;
        }
        let tail = probability.min(1.0 - probability);
        let (mut low, mut high) = (0.0, 40.0);
        for _ in 0..80 {
            let mid = f64::midpoint(low, high);
            if normal_cdf(-mid) > tail {
                low = mid;
            } else {
                high = mid;
            }
        }
        let magnitude = f64::midpoint(low, high);
        if probability < 0.5 {
            -magnitude
        } else {
            magnitude
        }
    }

    #[test]
    fn early_exit_preserves_fixed_iteration_bits() {
        for exponent in 0_u64..=1021 {
            for mantissa in [1_u64, 1 << 51, (1 << 52) - 1] {
                let p = f64::from_bits((exponent << 52) | mantissa);
                for probability in [p, 1.0 - p] {
                    if probability < 1.0 {
                        assert_eq!(
                            normal_quantile(probability).to_bits(),
                            fixed_iteration(probability).to_bits(),
                            "probability={probability:e}"
                        );
                    }
                }
            }
        }
        assert_eq!(normal_quantile(0.5).to_bits(), 0);
    }
}
