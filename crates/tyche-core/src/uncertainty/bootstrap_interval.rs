//! Equal-tail bootstrap intervals over caller-owned sorted replicate statistics.

use core::{fmt, num::NonZeroU64};
use eunomia::RealField;

use crate::statistics::{EmpiricalProbability, OrderError, ShapeError, SortedSample};

/// Failure to construct or evaluate a bootstrap interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BootstrapIntervalError {
    /// The exact probability in each tail must be strictly between zero and one half.
    InvalidTailProbability,
    /// The supplied replicate statistics are not a finite sorted sample.
    Replicates(OrderError),
    /// A basic interval requires a finite original statistic.
    NonFiniteEstimate,
    /// A reflected endpoint is outside the scalar's finite range.
    Unrepresentable,
    /// `BCa` needs at least three leave-one-out jackknife estimates.
    InsufficientJackknife,
    /// The jackknife estimates have no defined skewness (for example, they
    /// are constant).
    Jackknife(ShapeError),
    /// The bias probability is zero or one: the estimate lies outside the
    /// replicate range.
    DegenerateBias,
    /// The `BCa` adjustment crosses its pole, saturates a probability, or
    /// reverses the endpoints.
    SingularAdjustment,
}

impl fmt::Display for BootstrapIntervalError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidTailProbability => {
                formatter.write_str("tail probability must be in (0, 1/2)")
            }
            Self::Replicates(error) => fmt::Display::fmt(error, formatter),
            Self::NonFiniteEstimate => formatter.write_str("original statistic is not finite"),
            Self::Unrepresentable => {
                formatter.write_str("bootstrap interval endpoint out of range")
            }
            Self::InsufficientJackknife => {
                formatter.write_str("BCa requires three jackknife estimates")
            }
            Self::Jackknife(error) => write!(formatter, "BCa jackknife: {error}"),
            Self::DegenerateBias => formatter.write_str("BCa bias probability is zero or one"),
            Self::SingularAdjustment => {
                formatter.write_str("BCa adjustment is singular or saturated")
            }
        }
    }
}

impl core::error::Error for BootstrapIntervalError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Replicates(error) => Some(error),
            Self::Jackknife(error) => Some(error),
            _ => None,
        }
    }
}

/// Closed bootstrap confidence interval, distinct from a prediction interval.
///
/// The nominal tail probabilities do not guarantee finite-sample coverage.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct BootstrapConfidenceInterval<T> {
    lower: T,
    upper: T,
}

impl<T: Copy> BootstrapConfidenceInterval<T> {
    pub(super) const fn from_endpoints(lower: T, upper: T) -> Self {
        Self { lower, upper }
    }

    /// Lower endpoint.
    #[must_use]
    pub const fn lower(self) -> T {
        self.lower
    }

    /// Upper endpoint.
    #[must_use]
    pub const fn upper(self) -> T {
        self.upper
    }
}

/// Equal-tail bootstrap policy using empirical inverse-CDF (type 1) ranks.
///
/// For a nominal 95% interval use tail probability 1/40. Both ranks are
/// exact rational probabilities. This policy does not select a resampling
/// design or infer whether observations are independent. Generate replicate
/// statistics with an appropriate design, then sort them in caller storage.
/// A constant replicate distribution yields a point percentile interval;
/// this is not evidence of exact certainty or valid coverage.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub struct BootstrapIntervalPolicy {
    pub(super) lower: EmpiricalProbability,
    pub(super) upper: EmpiricalProbability,
}

impl BootstrapIntervalPolicy {
    /// Construct from the rational probability in each tail.
    ///
    /// # Errors
    /// Rejects zero or a probability greater than or equal to one half.
    pub fn new(numerator: u64, denominator: NonZeroU64) -> Result<Self, BootstrapIntervalError> {
        let complement = denominator
            .get()
            .checked_sub(numerator)
            .ok_or(BootstrapIntervalError::InvalidTailProbability)?;
        if numerator == 0 || numerator >= complement {
            return Err(BootstrapIntervalError::InvalidTailProbability);
        }
        Ok(Self {
            lower: EmpiricalProbability::new(numerator, denominator)
                .map_err(BootstrapIntervalError::Replicates)?,
            upper: EmpiricalProbability::new(complement, denominator)
                .map_err(BootstrapIntervalError::Replicates)?,
        })
    }

    /// Select the two empirical percentile endpoints.
    ///
    /// Validation is O(n); rank queries are O(1). No sorting, mutation or
    /// allocation occurs. The type-1 ranks may not contain the nominal
    /// probability mass exactly, particularly for small or tied samples.
    ///
    /// # Errors
    /// Rejects empty, nonfinite or decreasing replicate statistics.
    pub fn percentile<T: RealField>(
        self,
        sorted_replicates: &[T],
    ) -> Result<BootstrapConfidenceInterval<T>, BootstrapIntervalError> {
        let sample =
            SortedSample::new(sorted_replicates).map_err(BootstrapIntervalError::Replicates)?;
        Ok(BootstrapConfidenceInterval {
            lower: sample.empirical_quantile(self.lower),
            upper: sample.empirical_quantile(self.upper),
        })
    }

    /// Reflect percentile endpoints around the original estimate.
    ///
    /// Returns `[2*estimate - upper_quantile, 2*estimate - lower_quantile]`,
    /// each endpoint correctly rounded (one rounding of the exact value).
    /// When doubling the estimate is finite the doubling is exact and each
    /// endpoint needs one rounded subtraction. When it overflows, the
    /// endpoint is `2 * (estimate - quantile / 2)`: the subtraction rounds
    /// once and the final doubling is exact. Halving the quantile is exact
    /// unless it is subnormal or within a factor of two of the smallest
    /// normal, and then the reflected endpoint overflows either way. A
    /// finite reflected endpoint is never rejected just because
    /// `2 * estimate` overflows.
    ///
    /// # Errors
    /// Rejects invalid replicate statistics, a nonfinite estimate, or an
    /// unrepresentable reflected endpoint.
    pub fn basic<T: RealField>(
        self,
        estimate: T,
        sorted_replicates: &[T],
    ) -> Result<BootstrapConfidenceInterval<T>, BootstrapIntervalError> {
        if !estimate.is_finite() {
            return Err(BootstrapIntervalError::NonFiniteEstimate);
        }
        let percentile = self.percentile(sorted_replicates)?;
        let lower = reflect(estimate, percentile.upper());
        let upper = reflect(estimate, percentile.lower());
        if !lower.is_finite() || !upper.is_finite() {
            return Err(BootstrapIntervalError::Unrepresentable);
        }
        Ok(BootstrapConfidenceInterval { lower, upper })
    }
}

/// `2 * estimate - quantile`, rounded once.
#[inline]
fn reflect<T: RealField>(estimate: T, quantile: T) -> T {
    let doubled = estimate + estimate;
    if doubled.is_finite() {
        doubled - quantile
    } else {
        // |estimate| is at least half the largest finite value, so halving the
        // quantile can only lose bits far below the result's last place.
        (estimate - quantile.scale_binary(-1)).scale_binary(1)
    }
}
