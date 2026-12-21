//! Canonically ordered online statistics and sensitivity screening.

mod checked_moments;
mod covariance;
mod error;
/// Shared equal-width bin geometry.
pub mod histogram;
/// Hard histogram information estimators.
pub mod information;
pub(crate) mod mean;
pub(crate) mod normal;
mod order;
mod sensitivity;
mod shape;
mod variance;

use eunomia::RealField;

pub use checked_moments::CheckedMoments;
pub use covariance::{
    Covariance, CovarianceError, ReliabilityCovariance, ReliabilityError, ReliabilityMoments,
};
pub use error::InsufficientSamples;
pub use mean::CheckedMean;
pub use order::{
    EmpiricalProbability, LinearQuantileProbability, OrderError, SelectionSample, SortedSample,
    UnitProbability, binary_upper_tail_index, floor_quantiles_in_place,
};
pub use sensitivity::{
    CorrelationKind, CorrelationScreening, ElementaryEffects, ElementaryEffectsError, MorrisKind,
    MorrisReport, MorrisScreening, OnlineEstimator, Report, SensitivityKind, SensitivityReport,
    SobolIndices, SobolKind, SobolReport,
};
pub use shape::{ShapeError, ShapeStatistics, sample_shape};
pub use variance::{PopulationVariance, SampleVariance, VariancePolicy};

/// Observation count expressed in a statistic's scalar field.
///
/// This is the single home of the observation-count narrowing lint: every
/// estimator routes its `u64` count through here instead of repeating the
/// cast and its justification.
#[expect(
    clippy::cast_precision_loss,
    reason = "the generic numeric contract represents observation counts in T"
)]
pub(crate) fn count_as<T: RealField>(count: u64) -> T {
    T::from_f64(count as f64)
}

#[cfg(test)]
mod information_tests;
