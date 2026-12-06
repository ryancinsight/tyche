//! Zero-copy ensemble response view.

use crate::statistics::{CheckedMoments, CovarianceError, InsufficientSamples};
use eunomia::RealField;

/// Borrowed scalar responses in logical-index order.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(transparent)]
pub struct Ensemble<'a, T> {
    responses: &'a [T],
}

impl<'a, T: RealField> Ensemble<'a, T> {
    /// Borrow a response slice.
    pub const fn new(responses: &'a [T]) -> Self {
        Self { responses }
    }

    /// Borrow responses.
    #[must_use]
    pub const fn responses(self) -> &'a [T] {
        self.responses
    }

    /// Summarize in logical order.
    ///
    /// # Errors
    ///
    /// Rejects empty input, nonfinite responses, count overflow or
    /// unrepresentable centered arithmetic.
    pub fn moments(self) -> Result<CheckedMoments<T>, CovarianceError> {
        let mut moments = CheckedMoments::new();
        for &response in self.responses {
            moments.update(response)?;
        }
        if moments.is_empty() {
            Err(CovarianceError::InsufficientSamples(
                InsufficientSamples::new(1, 0),
            ))
        } else {
            Ok(moments)
        }
    }
}
