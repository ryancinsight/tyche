//! Uncertainty calibration and first-order propagation.

mod bca;
mod bootstrap_interval;
mod conformal;
mod error;
mod interval;
mod propagation;

pub use bca::BcaResult;
pub use bootstrap_interval::{
    BootstrapConfidenceInterval, BootstrapIntervalError, BootstrapIntervalPolicy,
};
pub use conformal::ConformalCalibrator;
pub use error::ConformalError;
pub use interval::PredictionInterval;

pub use propagation::{FactorPropagationError, propagate_factor_covariance};
