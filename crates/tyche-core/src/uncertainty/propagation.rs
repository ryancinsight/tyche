//! First-order (linear) propagation of input covariance through a Jacobian.
//!
//! For a model `y = f(x)` with Jacobian `J` at the operating point and input
//! covariance `C`, the first-order output covariance is `J C Jᵀ`. Three
//! entry points cover the common forms of `C`:
//!
//! - [`propagate_covariance`]: a dense covariance, validated as symmetric
//!   positive semidefinite (rank-deficient allowed) before use.
//! - [`propagate_factor_covariance`]: a factor `L` with `C = L Lᵀ`, where each
//!   column of `L` is one shared, unit-variance, independent source. The
//!   result is a Gram matrix, so no separate validation is needed.
//! - [`variance_budget`]: the signed terms `g_k C_kl g_l` of one output's
//!   variance, so a caller can see which inputs and which correlations drive
//!   it.
//!
//! Every inner product is Eunomia's `fused_dot`: the exact sum of products,
//! rounded once. Each output entry is therefore two correctly rounded
//! contractions (`J C` or `J L`, then the product with `Jᵀ` or its own
//! transpose), so cancellation between large opposite terms never loses a
//! small exact residual. With `J = [2^53, 1, -2^53]` and `L = [1, 1, 1]ᵀ` the
//! variance is exactly 1, where sequential binary64 addition gives 0.
//!
//! The kernels allocate nothing. Matrix shapes are const generics; the
//! arithmetic runs in shape-independent slice kernels, so each scalar type
//! compiles them once. This is a linearization: it ignores curvature and is
//! not a substitute for Monte Carlo propagation when `f` is strongly
//! nonlinear over the input spread.

use core::fmt;

use eunomia::RealField;

/// Failure of a first-order propagation or covariance validation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PropagationError {
    /// An input, output or source dimension is zero.
    EmptyDimension,
    /// A Jacobian, covariance or factor entry is NaN or infinite.
    NonFinite,
    /// A contraction's exact value is outside the scalar's finite range.
    Overflow,
    /// The covariance is not exactly symmetric at `(row, column)`.
    Asymmetric {
        /// Row of the first mismatched entry.
        row: usize,
        /// Column of the first mismatched entry.
        column: usize,
    },
    /// The covariance has a negative variance or a negative pivot beyond
    /// rounding at `index` (in pivoted elimination order, as an input index).
    NotPositiveSemidefinite {
        /// Input whose pivot was negative or whose correlation exceeds one.
        index: usize,
    },
}

impl fmt::Display for PropagationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyDimension => formatter.write_str("empty propagation dimension"),
            Self::NonFinite => formatter.write_str("nonfinite Jacobian, covariance or factor"),
            Self::Overflow => formatter.write_str("propagated covariance out of range"),
            Self::Asymmetric { row, column } => {
                write!(
                    formatter,
                    "covariance is not symmetric at ({row}, {column})"
                )
            }
            Self::NotPositiveSemidefinite { index } => {
                write!(
                    formatter,
                    "covariance is not positive semidefinite at input {index}"
                )
            }
        }
    }
}

impl core::error::Error for PropagationError {}

/// Rank of a validated covariance matrix.
///
/// The number of pivots above the rounding tolerance `n · ε · max(C_kk)`
/// in pivoted Cholesky elimination. A rank below the dimension means some
/// inputs are exact linear combinations of others (perfect correlation),
/// which first-order propagation handles without special treatment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub struct CovarianceRank {
    rank: usize,
    dimension: usize,
}

impl CovarianceRank {
    /// Numerical rank.
    #[must_use]
    pub const fn rank(self) -> usize {
        self.rank
    }

    /// Matrix dimension.
    #[must_use]
    pub const fn dimension(self) -> usize {
        self.dimension
    }

    /// Whether the rank equals the dimension.
    #[must_use]
    pub const fn is_full(self) -> bool {
        self.rank == self.dimension
    }
}

/// Check that a covariance is finite, exactly symmetric and positive
/// semidefinite up to rounding, and report its numerical rank.
///
/// Symmetry is exact (bitwise equal values, `+0 == -0`). Positive
/// semidefiniteness uses Cholesky elimination with complete diagonal
/// pivoting on a stack copy: a pivot below `-n · ε · max(C_kk)` (or a
/// negative variance) is refused, and pivots within that tolerance end the
/// elimination, provided the remaining entries are also within it. Runs in
/// `O(n³)` and allocates nothing.
///
/// # Errors
/// [`PropagationError::EmptyDimension`] for `N == 0`,
/// [`PropagationError::NonFinite`], [`PropagationError::Asymmetric`] and
/// [`PropagationError::NotPositiveSemidefinite`].
pub fn validate_covariance<T: RealField, const N: usize>(
    covariance: &[[T; N]; N],
) -> Result<CovarianceRank, PropagationError> {
    if N == 0 {
        return Err(PropagationError::EmptyDimension);
    }
    let mut work = *covariance;
    let mut order: [usize; N] = core::array::from_fn(|index| index);
    let rank = pivoted_rank(work.as_flattened_mut(), &mut order, N)?;
    Ok(CovarianceRank { rank, dimension: N })
}

/// First-order output covariance `J C Jᵀ` for a dense input covariance.
///
/// `jacobian[a][k]` is `∂y_a/∂x_k`; `covariance` is validated with
/// [`validate_covariance`] first. Each entry is computed as
/// `(J C)_a · J_b` with two correctly rounded dot products, and the result is
/// mirrored, so it is exactly symmetric.
///
/// # Errors
/// Any [`validate_covariance`] error, [`PropagationError::NonFinite`] for a
/// nonfinite Jacobian entry, [`PropagationError::EmptyDimension`] for no
/// outputs, and [`PropagationError::Overflow`].
pub fn propagate_covariance<T: RealField, const INPUTS: usize, const OUTPUTS: usize>(
    jacobian: &[[T; INPUTS]; OUTPUTS],
    covariance: &[[T; INPUTS]; INPUTS],
) -> Result<[[T; OUTPUTS]; OUTPUTS], PropagationError> {
    if OUTPUTS == 0 {
        return Err(PropagationError::EmptyDimension);
    }
    let _rank = validate_covariance(covariance)?;
    finite(jacobian.as_flattened())?;
    let mut projected = [[T::ZERO; INPUTS]; OUTPUTS];
    // (J C)_al = J_a · C_l, using the symmetry of C for contiguous rows.
    contract(
        jacobian.as_flattened(),
        covariance.as_flattened(),
        projected.as_flattened_mut(),
        INPUTS,
    )?;
    let mut output = [[T::ZERO; OUTPUTS]; OUTPUTS];
    gram_pairs(
        projected.as_flattened(),
        jacobian.as_flattened(),
        output.as_flattened_mut(),
        INPUTS,
    )?;
    Ok(output)
}

/// First-order output covariance `(J L)(J L)ᵀ` for a covariance factor.
///
/// `factor[k][s]` is the loading of input `k` on source `s`: the sources are
/// independent with unit variance, so `C = L Lᵀ`. `L` may be rectangular or
/// rank-deficient; a source shared by several inputs expresses their
/// correlation. The projection `B = J L` is correctly rounded entry by entry
/// and the output is its Gram matrix, correctly rounded entry by entry and
/// exactly symmetric.
///
/// # Errors
/// [`PropagationError::EmptyDimension`], [`PropagationError::NonFinite`] and
/// [`PropagationError::Overflow`].
pub fn propagate_factor_covariance<
    T: RealField,
    const INPUTS: usize,
    const OUTPUTS: usize,
    const SOURCES: usize,
>(
    jacobian: &[[T; INPUTS]; OUTPUTS],
    factor: &[[T; SOURCES]; INPUTS],
) -> Result<[[T; OUTPUTS]; OUTPUTS], PropagationError> {
    if INPUTS == 0 || OUTPUTS == 0 || SOURCES == 0 {
        return Err(PropagationError::EmptyDimension);
    }
    finite(jacobian.as_flattened())?;
    finite(factor.as_flattened())?;
    // Columns of L as contiguous rows, so every contraction is a slice dot.
    let mut loadings = [[T::ZERO; INPUTS]; SOURCES];
    for (input, row) in factor.iter().enumerate() {
        for (source, &value) in row.iter().enumerate() {
            loadings[source][input] = value;
        }
    }
    let mut projected = [[T::ZERO; SOURCES]; OUTPUTS];
    contract(
        jacobian.as_flattened(),
        loadings.as_flattened(),
        projected.as_flattened_mut(),
        INPUTS,
    )?;
    let mut output = [[T::ZERO; OUTPUTS]; OUTPUTS];
    gram_pairs(
        projected.as_flattened(),
        projected.as_flattened(),
        output.as_flattened_mut(),
        SOURCES,
    )?;
    Ok(output)
}

/// The signed terms of one output's first-order variance.
///
/// `term(k, l) = g_k C_kl g_l`; the diagonal terms are each input's direct
/// contribution and the off-diagonal pairs its correlated cross terms, which
/// may be negative. `total` is the variance `g C gᵀ` exactly as
/// [`propagate_covariance`] computes it, so the budget and the propagated
/// variance agree bit for bit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct VarianceBudget<T, const INPUTS: usize> {
    terms: [[T; INPUTS]; INPUTS],
    total: T,
}

impl<T: RealField, const INPUTS: usize> VarianceBudget<T, INPUTS> {
    /// `g_k C_kl g_l`, computed as `(g_k g_l) C_kl` with two roundings.
    #[must_use]
    pub fn term(&self, input: usize, other: usize) -> T {
        self.terms[input][other]
    }

    /// Every term, row `k` holding input `k`'s products with each input.
    #[must_use]
    pub const fn terms(&self) -> &[[T; INPUTS]; INPUTS] {
        &self.terms
    }

    /// Input `k`'s direct term `g_k² C_kk`.
    #[must_use]
    pub fn direct(&self, input: usize) -> T {
        self.terms[input][input]
    }

    /// Input `k`'s share `Σ_l g_k C_kl g_l`: its direct term plus half of
    /// every cross term it takes part in. The shares sum to the total up to
    /// one rounding each (each share is a correctly rounded sum).
    #[must_use]
    pub fn share(&self, input: usize) -> T {
        T::fused_sum(&self.terms[input])
    }

    /// The propagated variance `g C gᵀ`.
    #[must_use]
    pub const fn total(&self) -> T {
        self.total
    }
}

/// Split one output's first-order variance into its signed input terms.
///
/// `gradient` is one row of the Jacobian; `covariance` is validated as in
/// [`propagate_covariance`].
///
/// # Errors
/// As [`propagate_covariance`].
pub fn variance_budget<T: RealField, const INPUTS: usize>(
    gradient: &[T; INPUTS],
    covariance: &[[T; INPUTS]; INPUTS],
) -> Result<VarianceBudget<T, INPUTS>, PropagationError> {
    let total = propagate_covariance(&[*gradient], covariance)?[0][0];
    let mut terms = [[T::ZERO; INPUTS]; INPUTS];
    budget_terms(
        gradient,
        covariance.as_flattened(),
        terms.as_flattened_mut(),
    )?;
    Ok(VarianceBudget { terms, total })
}

fn finite<T: RealField>(values: &[T]) -> Result<(), PropagationError> {
    if values.iter().all(|value| value.is_finite()) {
        Ok(())
    } else {
        Err(PropagationError::NonFinite)
    }
}

// output[a][r] = left_a · right_r over rows of `width`; every result finite.
fn contract<T: RealField>(
    left: &[T],
    right: &[T],
    output: &mut [T],
    width: usize,
) -> Result<(), PropagationError> {
    let rows = right.len() / width;
    for (left_row, output_row) in left.chunks_exact(width).zip(output.chunks_exact_mut(rows)) {
        for (slot, right_row) in output_row.iter_mut().zip(right.chunks_exact(width)) {
            let value = T::fused_dot(left_row, right_row);
            if !value.is_finite() {
                return Err(PropagationError::Overflow);
            }
            *slot = value;
        }
    }
    Ok(())
}

// Symmetric output[a][b] = left_a · right_b, computed for b <= a and
// mirrored, so the result is exactly symmetric.
fn gram_pairs<T: RealField>(
    left: &[T],
    right: &[T],
    output: &mut [T],
    width: usize,
) -> Result<(), PropagationError> {
    let outputs = left.len() / width;
    for row in 0..outputs {
        let left_row = &left[row * width..(row + 1) * width];
        for column in 0..=row {
            let value = T::fused_dot(left_row, &right[column * width..(column + 1) * width]);
            if !value.is_finite() {
                return Err(PropagationError::Overflow);
            }
            output[row * outputs + column] = value;
            output[column * outputs + row] = value;
        }
    }
    Ok(())
}

fn budget_terms<T: RealField>(
    gradient: &[T],
    covariance: &[T],
    terms: &mut [T],
) -> Result<(), PropagationError> {
    let inputs = gradient.len();
    for (row, &left) in gradient.iter().enumerate() {
        for (column, &right) in gradient.iter().enumerate() {
            let weight = left * right;
            let value = weight * covariance[row * inputs + column];
            if !weight.is_finite() || !value.is_finite() {
                return Err(PropagationError::Overflow);
            }
            terms[row * inputs + column] = value;
        }
    }
    Ok(())
}

// Exact symmetry, finiteness and pivoted Cholesky rank of `matrix` (n × n,
// row-major, overwritten). `order` tracks the original input of each pivot.
fn pivoted_rank<T: RealField>(
    matrix: &mut [T],
    order: &mut [usize],
    n: usize,
) -> Result<usize, PropagationError> {
    finite(matrix)?;
    for row in 0..n {
        for column in 0..row {
            if matrix[row * n + column] != matrix[column * n + row] {
                return Err(PropagationError::Asymmetric { row, column });
            }
        }
    }
    let mut largest = T::ZERO;
    for index in 0..n {
        let variance = matrix[index * n + index];
        if variance < T::ZERO {
            return Err(PropagationError::NotPositiveSemidefinite { index });
        }
        largest = largest.max_scalar(variance);
    }
    if largest == T::ZERO {
        return if matrix.iter().all(|value| *value == T::ZERO) {
            Ok(0)
        } else {
            Err(PropagationError::NotPositiveSemidefinite {
                index: first_nonzero_row(matrix, n),
            })
        };
    }
    let tolerance =
        crate::statistics::count_as::<T>(u64::try_from(n).expect("supported pointer width"))
            * T::EPSILON
            * largest;
    for step in 0..n {
        // Complete pivoting on the remaining diagonal.
        let mut pivot = step;
        for candidate in step + 1..n {
            if matrix[candidate * n + candidate] > matrix[pivot * n + pivot] {
                pivot = candidate;
            }
        }
        swap_symmetric(matrix, n, step, pivot);
        order.swap(step, pivot);
        let diagonal = matrix[step * n + step];
        if diagonal < -tolerance {
            return Err(PropagationError::NotPositiveSemidefinite { index: order[step] });
        }
        if diagonal <= tolerance {
            // The remaining block must vanish to within rounding.
            for row in step..n {
                for column in step..n {
                    if matrix[row * n + column].abs() > tolerance {
                        return Err(PropagationError::NotPositiveSemidefinite {
                            index: order[row],
                        });
                    }
                }
            }
            return Ok(step);
        }
        let root = diagonal.sqrt();
        for row in step + 1..n {
            matrix[row * n + step] = matrix[row * n + step] / root;
        }
        for row in step + 1..n {
            let left = matrix[row * n + step];
            for column in step + 1..=row {
                let updated = matrix[row * n + column] - left * matrix[column * n + step];
                matrix[row * n + column] = updated;
                matrix[column * n + row] = updated;
            }
        }
    }
    Ok(n)
}

fn swap_symmetric<T: Copy>(matrix: &mut [T], n: usize, first: usize, second: usize) {
    if first == second {
        return;
    }
    for index in 0..n {
        matrix.swap(first * n + index, second * n + index);
    }
    for index in 0..n {
        matrix.swap(index * n + first, index * n + second);
    }
}

fn first_nonzero_row<T: RealField>(matrix: &[T], n: usize) -> usize {
    matrix
        .chunks_exact(n)
        .position(|row| row.iter().any(|value| *value != T::ZERO))
        .unwrap_or(0)
}
