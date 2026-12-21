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
//! Accuracy, using Eunomia's correctly rounded `fused_dot` throughout:
//!
//! - [`propagate_covariance`] returns every entry of `J C Jᵀ` correctly
//!   rounded: each term `J_ak J_bl C_kl` is written exactly as a pair product
//!   split into its rounded value and residual, times the third factor, and
//!   all `2n²` pieces are summed in one rounding. Cancellation keeps the
//!   exact residual in every order (`J = [2^53, 1, -2^53]` with an all-ones
//!   `C` gives exactly 1). When `J_ak J_bl` overflows or leaves the normal
//!   range, another pair of the three factors is split instead. A term is
//!   refused only when all three of its pairwise products overflow (so the
//!   term exceeds `MAX^(3/2)`), and inexact only when all three are far
//!   below the normal range (so the term is below the least subnormal). Cost is `O(n²)` per entry, `O(m² n²)` for `m` outputs: on a
//!   2.3 GHz Xeon about 0.4 µs, 16 µs and 0.2 ms at `n = m = 3`, 8 and 16,
//!   against 8 ns, 0.17 µs and 1.6 µs for a naive `O(n³)` evaluation (see
//!   `benches/propagation`). [`propagate_factor_covariance`] is several times
//!   cheaper at larger widths.
//! - [`propagate_factor_covariance`] rounds `B = J L` entry by entry and then
//!   each Gram entry `B_a · B_b` once. Diagonal entries (sums of squares) are
//!   within a few ulps; an off-diagonal entry is within about
//!   `u (2 Σ_s |B_as B_bs| + |result|)` of exact. Cost is `O(m s (n + m))`.
//!
//! Neither form certifies that the rounded output is positive semidefinite:
//! if `C` is indefinite within [`validate_covariance`]'s tolerance, a
//! propagated variance can be slightly negative.
//!
//! The kernels allocate nothing. [`propagate_covariance`] keeps `5n²`
//! scalars of scratch on the stack (`4n²` for the pieces, `n²` for
//! validation): about 40 KiB for `f64` at `n = 32` and 0.6 MiB at 128, so
//! use [`propagate_factor_covariance`] or a larger stack for wide models.
//! Matrix shapes are const generics; the
//! arithmetic runs in shape-independent slice kernels, so each scalar type
//! compiles them once. Positive semidefiniteness is checked here, by a
//! shifted Cholesky test, rather than through a general factorization
//! provider because only a yes-or-no answer and the rank are needed for these
//! small fixed widths; no factor is exposed. This is a linearization: it ignores curvature and is not a
//! substitute for Monte Carlo propagation when `f` is strongly nonlinear over
//! the input spread.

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
    /// The covariance is not positive semidefinite to rounding: input
    /// `index` has a negative variance, a zero variance with a nonzero
    /// covariance, or is where the shifted Cholesky test failed.
    NotPositiveSemidefinite {
        /// The input, as an index into the covariance.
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
/// The number of pivots above `δ = n (n + 5) ε` in Cholesky elimination with
/// complete diagonal pivoting of the correlation matrix
/// `R = D^-½ C D^-½` of the inputs with nonzero variance (those with zero
/// variance add nothing). Scaling by the variances first makes the rank
/// independent of the inputs' units: a rank below the dimension means some
/// inputs have zero variance or are, to that tolerance, linear combinations
/// of others (perfect correlation), which first-order propagation handles
/// without special treatment.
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
/// Symmetry is exact (equal values, `+0 == -0`). A negative variance is
/// refused, and an input with zero variance must have zero covariance with
/// every other input. The other inputs are scaled to their correlation
/// matrix `R_kl = C_kl / sqrt(C_kk C_ll)`, and `R` is accepted when an
/// unpivoted Cholesky factorization of `R + δI` completes with positive
/// pivots, `δ = n (n + 5) ε`. By Higham's backward error bound for Cholesky
/// (*Accuracy and Stability of Numerical Algorithms*, 2nd ed., Thm 10.3) and
/// the few roundings in forming `R`, this refuses only when `R` has an
/// eigenvalue below about `-δ/2` and accepts only when every eigenvalue is
/// above about `-3δ/2`, so a rank-deficient covariance whose entries were
/// rounded is accepted. A refusal names the input at which the factorization
/// failed. Because `R` has a unit diagonal, the test does not depend on the
/// inputs' scales; it assumes the variances are normal numbers, since a
/// subnormal variance carries more than a unit roundoff of relative error.
/// `δ` grows as `n²`, so the test is meaningful only while `δ` is well below
/// one (for `f32`, `n` up to a few hundred).
/// Every comparison refuses NaN. Runs in `O(n³)`, with `n²` scalars of stack
/// scratch, and allocates nothing.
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
    let mut work = [[T::ZERO; N]; N];
    let mut active = [0; N];
    let rank = check_covariance(
        covariance.as_flattened(),
        work.as_flattened_mut(),
        &mut active,
        N,
    )?;
    Ok(CovarianceRank { rank, dimension: N })
}

/// First-order output covariance `J C Jᵀ` for a dense input covariance,
/// every entry correctly rounded.
///
/// `jacobian[a][k]` is `∂y_a/∂x_k`; `covariance` is validated with
/// [`validate_covariance`] first. Entry `(a, b)` is the exact
/// `Σ_k Σ_l J_ak J_bl C_kl` rounded once: each term is split exactly into a
/// rounded pair product, its residual and the third factor, and all `2 n²`
/// pieces are summed by one `fused_dot` (see the module documentation for
/// the cost and the two out-of-range exceptions). The result is mirrored,
/// so it is exactly symmetric.
///
/// # Errors
/// Any [`validate_covariance`] error, [`PropagationError::NonFinite`] for a
/// nonfinite Jacobian entry, [`PropagationError::EmptyDimension`] for no
/// outputs, and [`PropagationError::Overflow`] when an entry is outside the
/// finite range or a term `J_ak J_bl C_kl` has all three pairwise products
/// outside it.
pub fn propagate_covariance<T: RealField, const INPUTS: usize, const OUTPUTS: usize>(
    jacobian: &[[T; INPUTS]; OUTPUTS],
    covariance: &[[T; INPUTS]; INPUTS],
) -> Result<[[T; OUTPUTS]; OUTPUTS], PropagationError> {
    if OUTPUTS == 0 {
        return Err(PropagationError::EmptyDimension);
    }
    let _rank = validate_covariance(covariance)?;
    finite(jacobian.as_flattened())?;
    // Every term J_ak J_bl C_kl as (hi + lo) * other, exactly; scratch for
    // the 2n² pieces and their multipliers.
    let mut pieces = [[[T::ZERO; INPUTS]; INPUTS]; 2];
    let mut others = [[[T::ZERO; INPUTS]; INPUTS]; 2];
    let threshold = exact_split_threshold::<T>();
    let mut output = [[T::ZERO; OUTPUTS]; OUTPUTS];
    for row in 0..OUTPUTS {
        for column in 0..=row {
            let value = quadratic_form(
                &jacobian[row],
                &jacobian[column],
                covariance.as_flattened(),
                pieces.as_flattened_mut().as_flattened_mut(),
                others.as_flattened_mut().as_flattened_mut(),
                threshold,
            )?;
            output[row][column] = value;
            output[column][row] = value;
        }
    }
    Ok(output)
}

/// First-order output covariance `(J L)(J L)ᵀ` for a covariance factor.
///
/// `factor[k][s]` is the loading of input `k` on source `s`: the sources are
/// independent with unit variance, so `C = L Lᵀ`. `L` may be rectangular or
/// rank-deficient; a source shared by several inputs expresses their
/// correlation. The projection `B = J L` is correctly rounded entry by entry
/// and the output is its Gram matrix `B_a · B_b`, rounded once per entry and
/// exactly symmetric (see the module documentation for the error bound).
/// Faster than [`propagate_covariance`] when there are few sources.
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
/// [`propagate_covariance`] computes it (correctly rounded), so the budget
/// and the propagated variance agree bit for bit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct VarianceBudget<T, const INPUTS: usize> {
    terms: [[T; INPUTS]; INPUTS],
    shares: [T; INPUTS],
    total: T,
}

impl<T: RealField, const INPUTS: usize> VarianceBudget<T, INPUTS> {
    /// `g_k C_kl g_l`, correctly rounded (unless the term is far below the
    /// normal range; see [`propagate_covariance`]).
    ///
    /// # Panics
    /// If either index is not below `INPUTS`.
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
    ///
    /// # Panics
    /// If `input` is not below `INPUTS`.
    #[must_use]
    pub fn direct(&self, input: usize) -> T {
        self.terms[input][input]
    }

    /// Every input's share, as [`share`](Self::share) gives it.
    #[must_use]
    pub const fn shares(&self) -> &[T; INPUTS] {
        &self.shares
    }

    /// Input `k`'s share `Σ_l g_k C_kl g_l`, correctly rounded from the exact
    /// terms: its direct term plus one of the two equal halves
    /// `term(k, l) = term(l, k)` of each cross pair it is in. The shares sum
    /// exactly to the variance, but each is rounded on its own, so their
    /// rounded sum need not equal the (correctly rounded) total.
    ///
    /// # Panics
    /// If `input` is not below `INPUTS`.
    #[must_use]
    pub fn share(&self, input: usize) -> T {
        self.shares[input]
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
/// As [`propagate_covariance`], and also [`PropagationError::Overflow`] when
/// any single term `g_k C_kl g_l` or share is outside the finite range, even
/// if the total is not (cross terms of opposite sign can cancel in the total).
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
    let mut shares = [T::ZERO; INPUTS];
    let mut pieces = [[T::ZERO; INPUTS]; 2];
    let mut others = [[T::ZERO; INPUTS]; 2];
    let threshold = exact_split_threshold::<T>();
    for (input, share) in shares.iter_mut().enumerate() {
        *share = quadratic_form(
            &gradient[input..=input],
            gradient,
            &covariance[input],
            pieces.as_flattened_mut(),
            others.as_flattened_mut(),
            threshold,
        )?;
    }
    Ok(VarianceBudget {
        terms,
        shares,
        total,
    })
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

// Below this magnitude the rounding error of a product may not be
// representable, so `fma(a, b, -a·b)` is not its exact residual:
// 2^(emin + p) from the least subnormal 2^(emin - p + 1) and ε = 2^(1 - p).
fn exact_split_threshold<T: RealField>() -> T {
    let epsilon = T::EPSILON;
    (T::ZERO.next_up() / epsilon / epsilon) * (T::ONE + T::ONE)
}

// `a·b·c` as `(hi + lo)·other` exactly, with `hi` the rounded product of the
// pair chosen. The pair `a·b` is used when its product is safely inside the
// normal range; otherwise the pair with the largest finite product, so that a
// term whose pairwise product overflows but whose triple product is finite is
// still exact. When every pair overflows the triple product exceeds
// MAX^(3/2), so the term itself is out of range. A term is inexact only when
// every pair product is below `threshold`, which puts the term below about
// `threshold^(3/2)`.
#[inline]
fn split_triple<T: RealField>(a: T, b: T, c: T, threshold: T) -> Option<(T, T, T)> {
    let product = a * b;
    if product.is_finite() && product.abs() >= threshold {
        return Some((product, a.scalar_fmadd(b, -product), c));
    }
    split_triple_slow(a, b, c)
}

#[cold]
fn split_triple_slow<T: RealField>(a: T, b: T, c: T) -> Option<(T, T, T)> {
    let mut best: Option<(T, T, T, T)> = None;
    for (left, right, other) in [(a, b, c), (a, c, b), (b, c, a)] {
        let product = left * right;
        if product.is_finite() && best.is_none_or(|(held, _, _, _)| product.abs() > held.abs()) {
            best = Some((product, left, right, other));
        }
    }
    best.map(|(product, left, right, other)| (product, left.scalar_fmadd(right, -product), other))
}

// Σ_k Σ_l left_k right_l C_kl, rounded once, for C row-major with
// `right.len()` columns and `left.len()` rows. `pieces` and `others` are
// scratch of twice C's length.
fn quadratic_form<T: RealField>(
    left: &[T],
    right: &[T],
    covariance: &[T],
    pieces: &mut [T],
    others: &mut [T],
    threshold: T,
) -> Result<T, PropagationError> {
    let width = right.len();
    let block = left.len() * width;
    let (high, low) = pieces.split_at_mut(block);
    let (high_other, low_other) = others.split_at_mut(block);
    for (row, &factor) in left.iter().enumerate() {
        for (column, &other) in right.iter().enumerate() {
            let index = row * width + column;
            let (rounded, residual, multiplier) =
                split_triple(factor, other, covariance[index], threshold)
                    .ok_or(PropagationError::Overflow)?;
            high[index] = rounded;
            low[index] = residual;
            high_other[index] = multiplier;
            low_other[index] = multiplier;
        }
    }
    let value = T::fused_dot(pieces, others);
    if value.is_finite() {
        Ok(value)
    } else {
        Err(PropagationError::Overflow)
    }
}

fn budget_terms<T: RealField>(
    gradient: &[T],
    covariance: &[T],
    terms: &mut [T],
) -> Result<(), PropagationError> {
    let inputs = gradient.len();
    let threshold = exact_split_threshold::<T>();
    for (row, &left) in gradient.iter().enumerate() {
        for (column, &right) in gradient.iter().enumerate() {
            let index = row * inputs + column;
            let (high, low, other) = split_triple(left, right, covariance[index], threshold)
                .ok_or(PropagationError::Overflow)?;
            let value = T::fused_dot(&[high, low], &[other, other]);
            if !value.is_finite() {
                return Err(PropagationError::Overflow);
            }
            terms[index] = value;
        }
    }
    Ok(())
}

// Finiteness, exact symmetry, nonnegative variances and zero rows for zero
// variances; then, on the active inputs' correlation matrix R (scratch
// `work`, at least n², and `active`, at least n), unpivoted Cholesky of
// R + δI decides positive semidefiniteness and pivoted Cholesky of R gives
// the rank. Every comparison refuses NaN.
fn check_covariance<T: RealField>(
    covariance: &[T],
    work: &mut [T],
    active: &mut [usize],
    n: usize,
) -> Result<usize, PropagationError> {
    finite(covariance)?;
    for row in 0..n {
        for column in 0..row {
            if covariance[row * n + column] != covariance[column * n + row] {
                return Err(PropagationError::Asymmetric { row, column });
            }
        }
    }
    let mut count = 0;
    for input in 0..n {
        let variance = covariance[input * n + input];
        if variance < T::ZERO
            || (variance == T::ZERO
                && covariance[input * n..(input + 1) * n]
                    .iter()
                    .any(|value| *value != T::ZERO))
        {
            return Err(PropagationError::NotPositiveSemidefinite { index: input });
        }
        if variance > T::ZERO {
            active[count] = input;
            count += 1;
        }
    }
    if count == 0 {
        return Ok(0);
    }
    let active = &active[..count];
    let work = &mut work[..count * count];
    let shift = semidefinite_shift::<T>(count);
    correlations(covariance, n, active, work, shift);
    for step in 0..count {
        let pivot = work[step * count + step];
        if !exceeds(pivot, T::ZERO) {
            return Err(PropagationError::NotPositiveSemidefinite {
                index: active[step],
            });
        }
        eliminate(work, count, step, pivot.sqrt());
    }
    correlations(covariance, n, active, work, T::ZERO);
    for step in 0..count {
        let mut pivot = step;
        for candidate in step + 1..count {
            if work[candidate * count + candidate] > work[pivot * count + pivot] {
                pivot = candidate;
            }
        }
        swap_symmetric(work, count, step, pivot);
        let diagonal = work[step * count + step];
        if !exceeds(diagonal, shift) {
            return Ok(step);
        }
        eliminate(work, count, step, diagonal.sqrt());
    }
    Ok(count)
}

// δ = n (n + 5) ε: twice the unit roundoff times n² + 5n, which covers the
// Cholesky backward error n γ_(n+1) and the equilibration's few roundings per
// entry (see `validate_covariance`).
fn semidefinite_shift<T: RealField>(count: usize) -> T {
    let count = u64::try_from(count).expect("supported pointer width");
    crate::statistics::count_as::<T>(count * (count + 5)) * T::EPSILON
}

// work = R + shift·I over the active inputs, R_kl = (C_kl / σ_k) / σ_l. For
// a PSD C, |C_kl / σ_k| <= σ_l, so nothing overflows; otherwise an infinite
// or NaN correlation fails the elimination.
fn correlations<T: RealField>(
    covariance: &[T],
    n: usize,
    active: &[usize],
    work: &mut [T],
    shift: T,
) {
    let count = active.len();
    for (row, &input) in active.iter().enumerate() {
        let deviation = covariance[input * n + input].sqrt();
        for (column, &other) in active.iter().enumerate() {
            work[row * count + column] = if row == column {
                T::ONE + shift
            } else {
                covariance[input * n + other] / deviation / covariance[other * n + other].sqrt()
            };
        }
    }
}

// One Cholesky step on the symmetric trailing block below `step`.
fn eliminate<T: RealField>(work: &mut [T], count: usize, step: usize, root: T) {
    for row in step + 1..count {
        work[row * count + step] = work[row * count + step] / root;
    }
    for row in step + 1..count {
        let left = work[row * count + step];
        for column in step + 1..=row {
            let updated = work[row * count + column] - left * work[column * count + step];
            work[row * count + column] = updated;
            work[column * count + row] = updated;
        }
    }
}

// `value > limit`, false when either is NaN.
fn exceeds<T: PartialOrd + Copy>(value: T, limit: T) -> bool {
    matches!(
        value.partial_cmp(&limit),
        Some(core::cmp::Ordering::Greater)
    )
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
