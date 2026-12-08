//! First-order covariance propagation from a caller-supplied covariance factor.

use core::fmt;
use eunomia::RealField;

/// Failure of a first-order factor propagation operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FactorPropagationError {
    /// The input, output or source-column dimension is zero.
    EmptyDimension,
    /// A Jacobian or factor entry is not finite.
    NonFinite,
    /// A product or partial sum is outside the supported scalar range.
    Unrepresentable,
    /// A nonzero summand was completely absorbed by rounded addition.
    LostSummand,
}

impl fmt::Display for FactorPropagationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyDimension => formatter.write_str("empty propagation dimension"),
            Self::NonFinite => formatter.write_str("nonfinite Jacobian or covariance factor"),
            Self::Unrepresentable => formatter.write_str("propagation arithmetic out of range"),
            Self::LostSummand => formatter.write_str("propagation addition lost a nonzero summand"),
        }
    }
}

impl core::error::Error for FactorPropagationError {}

// This is the checked accumulation policy for this statistical contraction,
// not a general matrix operation or a covariance factorization.
fn accumulate<T: RealField>(sum: T, left: T, right: T) -> Result<T, FactorPropagationError> {
    let product = left * right;
    if !product.is_finite() || (product == T::ZERO && left != T::ZERO && right != T::ZERO) {
        return Err(FactorPropagationError::Unrepresentable);
    }
    let result = sum + product;
    if !result.is_finite() {
        return Err(FactorPropagationError::Unrepresentable);
    }
    // Interim refusal, not a compensated dot product: do not silently
    // discard an entire nonzero term before subsequent cancellation.
    if (result == sum && product != T::ZERO) || (result == product && sum != T::ZERO) {
        return Err(FactorPropagationError::LostSummand);
    }
    Ok(result)
}

/// Propagate a supplied covariance factor through a fixed-width Jacobian.
///
/// For a real input covariance represented as C = L Lᵀ, compute
/// B = J L and the joint output covariance B Bᵀ. The factor may be
/// rectangular or rank deficient; its columns represent shared sources
/// with identity covariance (uncorrelated, unit-variance coordinates).
/// The caller supplies compatible standardized coordinates (or numerical
/// interval coordinates with consistent units). This kernel performs no
/// dimensional inference, factorization, or validation of a separate C.
/// It is a first-order approximation for nonlinear measurement models.
///
/// The scalar arithmetic and traversal order are explicit. No heap is
/// allocated; the projected factor and returned matrix require storage
/// proportional to OUTPUTS × (SOURCES + OUTPUTS), so this API is intended
/// for small fixed-width studies. Rounded entries are mirrored exactly.
/// This does not certify the positive semidefiniteness of the rounded output
/// or guarantee accurate results under ill-conditioned cancellation.
/// Complete absorption of a nonzero summand is conservatively refused,
/// even if the final rounded value would have been accurate. Partial
/// rounding of products or sums can still affect cancellation accuracy.
/// This is an interim draft policy pending a provider accumulation contract.
/// Out-of-range intermediate products are rejected even when an alternative
/// scaling or accumulation order could recover the final answer.
///
/// # Errors
/// Rejects empty dimensions, nonfinite entries, nonfinite products/sums
/// products of nonzero operands rounded to zero, and additions that
/// completely absorb a nonzero summand.
pub fn propagate_factor_covariance<
    T: RealField,
    const INPUTS: usize,
    const OUTPUTS: usize,
    const SOURCES: usize,
>(
    jacobian: &[[T; INPUTS]; OUTPUTS],
    factor: &[[T; SOURCES]; INPUTS],
) -> Result<[[T; OUTPUTS]; OUTPUTS], FactorPropagationError> {
    if INPUTS == 0 || OUTPUTS == 0 || SOURCES == 0 {
        return Err(FactorPropagationError::EmptyDimension);
    }
    if jacobian.iter().flatten().any(|value| !value.is_finite())
        || factor.iter().flatten().any(|value| !value.is_finite())
    {
        return Err(FactorPropagationError::NonFinite);
    }

    let mut projected = [[T::ZERO; SOURCES]; OUTPUTS];
    for (gradient, projected_row) in jacobian.iter().zip(&mut projected) {
        for (&derivative, factor_row) in gradient.iter().zip(factor) {
            for (sum, &entry) in projected_row.iter_mut().zip(factor_row) {
                *sum = accumulate(*sum, derivative, entry)?;
            }
        }
    }

    let mut covariance = [[T::ZERO; OUTPUTS]; OUTPUTS];
    for (row, left) in projected.iter().enumerate() {
        for (col, right) in projected.iter().take(row + 1).enumerate() {
            let mut value = T::ZERO;
            for (&a, &b) in left.iter().zip(right) {
                value = accumulate(value, a, b)?;
            }
            covariance[row][col] = value;
            covariance[col][row] = value;
        }
    }
    Ok(covariance)
}
