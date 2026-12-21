//! Distribution-free conformal calibration, bootstrap confidence intervals
//! and first-order uncertainty propagation.

mod bca;
mod bootstrap_interval;
mod conformal;
mod error;
mod interval;
mod propagation;

pub use bca::BcaInterval;
pub use bootstrap_interval::{
    BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy,
};
pub use conformal::{ConformalCalibrator, ConformalQuantile};
pub use error::ConformalError;
pub use interval::PredictionInterval;
pub use propagation::{
    CovarianceRank, PropagationError, VarianceBudget, propagate_covariance,
    propagate_factor_covariance, validate_covariance, variance_budget,
};
