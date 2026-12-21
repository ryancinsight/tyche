//! Distribution-free conformal uncertainty calibration.

mod conformal;
mod error;
mod interval;

pub use conformal::{ConformalCalibrator, ConformalQuantile};
pub use error::ConformalError;
pub use interval::PredictionInterval;
