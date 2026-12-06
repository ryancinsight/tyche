//! Borrowed ensemble views and model contracts.

mod bagging;
mod model;
mod view;

pub use bagging::{BaggedModel, Bagging, BaggingError, BaggingPredictionError};
pub use model::{ResponseReducer, StudyModel, TrainableModel};
pub use view::Ensemble;
