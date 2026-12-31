//! Distribution-free conformal calibration, bootstrap confidence intervals
//! and first-order and Monte Carlo uncertainty propagation.

mod bca;
mod bootstrap_interval;
mod conformal;
mod error;
pub mod gum;
mod interval;
pub mod kalman;
mod monte_carlo;
mod propagation;

pub use bca::BcaInterval;
pub use bootstrap_interval::{
    BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy,
};
pub use conformal::{ConformalCalibrator, ConformalQuantile};
pub use error::ConformalError;
pub use interval::PredictionInterval;
pub use kalman::{ConstantVelocityKalman, ConstantVelocityKalmanConfig, KalmanError};
pub use monte_carlo::{
    CorrelatedGaussian, FirstOrderComparison, MIN_ADAPTIVE_BATCHES, MonteCarloError,
    MonteCarloPolicy, MonteCarloReport, MonteCarloStop, propagate_monte_carlo,
};
pub use propagation::{
    CovarianceRank, PropagationError, VarianceBudget, propagate_covariance,
    propagate_factor_covariance, validate_covariance, variance_budget,
};
