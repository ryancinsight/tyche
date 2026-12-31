//! Atlas reproducible uncertainty-study foundation.
//!
//! Tyche owns study identity, parameter spaces, random-access experimental
//! designs, ensemble summaries, sensitivity screening, and conformal
//! calibration. Moirai owns execution and Consus owns persistence.
//! The optional `hermes` feature enables replay-compatible SIMD transforms
//! through `HermesSampler`. The default sampling algorithms stay unchanged.

#![no_std]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

extern crate alloc;

/// Validated parameter and parameter-space contracts.
pub mod design;
/// Scalar probability distributions and their inverses.
pub mod distribution;
/// Borrowed ensemble views and statically dispatched model contracts.
pub mod ensemble;
/// Deterministic random-access experimental designs.
pub mod sampling;
/// Online ensemble statistics and sensitivity screening.
pub mod statistics;
/// Reproducible study specifications and generated samples.
pub mod study;
/// Uncertainty calibration, propagation and coverage.
pub mod uncertainty;

pub use design::{InvalidParameter, Parameter, ParameterSpace, SpaceError};
pub use distribution::{
    Bernoulli, Beta, Binomial, ChiSquared, ContinuousDistribution, DiscreteDistribution,
    DistributionError, Exponential, FisherF, Gamma, Normal, Poisson, StudentT, Uniform,
};
pub use ensemble::{
    BaggedModel, Bagging, BaggingError, BaggingPredictionError, Ensemble, ResponseReducer,
    StudyModel, TrainableModel,
};
#[cfg(feature = "hermes")]
pub use sampling::HermesSampler;
pub use sampling::{
    Bootstrap, BootstrapError, BootstrapEvaluationError, Categorical, CategoryCount, CategoryIndex,
    Counter, Design, DigitalShift, DiscreteImportance, DiscreteWeights, ImportanceError,
    ImportanceSample, LatinHypercube, MovingBlockBootstrap, MovingBlockError, Permutation,
    PermutationError, RuntimeSampleError, RuntimeSobol, SampleIndexError, SampleScalar,
    SampleStream, Seed, Sobol, SobolDimensionError, SobolDimensions, SobolRange, SobolRangeError,
    SobolScramble, SplitMix64, StandardNormal, StratifiedBootstrap, StratifiedError,
    StreamAlgorithm, StreamDomain, StreamExhausted, StreamVersion, Subsample, Unscrambled,
    UserDomain, WeightError, WeightedCategorical,
};
pub use statistics::{
    CheckedMean, CheckedMoments, CorrelationKind, CorrelationScreening, Covariance,
    CovarianceError, ElementaryEffects, ElementaryEffectsError, InsufficientSamples, MorrisKind,
    MorrisReport, MorrisScreening, OnlineEstimator, PopulationVariance, Report, SampleVariance,
    SensitivityKind, SensitivityReport, SobolIndices, SobolKind, SobolReport, VariancePolicy,
};
pub use study::{Sample, Study, StudyError};
pub use uncertainty::{
    BcaInterval, BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy,
    ConformalCalibrator, ConformalError, ConformalQuantile, ConstantVelocityKalman,
    ConstantVelocityKalmanConfig, CorrelatedGaussian, CovarianceRank, FirstOrderComparison,
    KalmanError, MIN_ADAPTIVE_BATCHES, MonteCarloError, MonteCarloPolicy, MonteCarloReport,
    MonteCarloStop, PredictionInterval, PropagationError, VarianceBudget, propagate_covariance,
    propagate_factor_covariance, propagate_monte_carlo, validate_covariance, variance_budget,
};
