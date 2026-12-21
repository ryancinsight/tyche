//! First-order propagation against independent integer contractions.

#![expect(
    clippy::float_cmp,
    reason = "every expected value is an exact small integer or power of two"
)]

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::uncertainty::{
    PropagationError, propagate_covariance, propagate_factor_covariance, validate_covariance,
    variance_budget,
};

fn matrix<T: RealField, const R: usize, const C: usize>(rows: [[f64; C]; R]) -> [[T; C]; R] {
    rows.map(|row| row.map(T::from_f64))
}

// L Lᵀ = [[4, 1], [1, 9]] from six independent sources; J C Jᵀ contracted
// by hand in integers is [[44, -1], [-1, 39]].
fn correlated<T: RealField>() {
    let factor = matrix::<T, 2, 6>([
        [1.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ]);
    let covariance = matrix::<T, 2, 2>([[4.0, 1.0], [1.0, 9.0]]);
    let jacobian = matrix::<T, 2, 2>([[1.0, 2.0], [3.0, -1.0]]);
    let expected = matrix::<T, 2, 2>([[44.0, -1.0], [-1.0, 39.0]]);
    assert_eq!(
        propagate_factor_covariance(&jacobian, &factor),
        Ok(expected)
    );
    assert_eq!(propagate_covariance(&jacobian, &covariance), Ok(expected));

    // Equal standard uncertainty 2 with correlation +1, 0 and -1 through
    // y = x1 - x2: variances 0, 8 and 16, by factor and by dense matrix.
    let gradient = [[T::ONE, -T::ONE]];
    for (factor, dense, variance) in [
        ([[2.0, 0.0], [2.0, 0.0]], [[4.0, 4.0], [4.0, 4.0]], 0.0),
        ([[2.0, 0.0], [0.0, 2.0]], [[4.0, 0.0], [0.0, 4.0]], 8.0),
        ([[2.0, 0.0], [-2.0, 0.0]], [[4.0, -4.0], [-4.0, 4.0]], 16.0),
    ] {
        let variance = [[T::from_f64(variance)]];
        assert_eq!(
            propagate_factor_covariance(&gradient, &matrix(factor)),
            Ok(variance)
        );
        assert_eq!(
            propagate_covariance(&gradient, &matrix(dense)),
            Ok(variance)
        );
    }
}

#[test]
fn correlated_joint_output_covariance() {
    correlated::<f32>();
    correlated::<f64>();
    correlated::<F32>();
    correlated::<F64>();
}

// Exact variance 1 from J = [L, 1, -L] with all-ones covariance, in every
// order: sequential addition of the projection returns 0 for two orders.
fn cancellation<T: RealField>(large: f64) {
    let large = T::from_f64(large);
    let factor = [[T::ONE], [T::ONE], [T::ONE]];
    let ones = [[T::ONE; 3]; 3];
    for gradient in [
        [large, T::ONE, -large],
        [T::ONE, large, -large],
        [large, -large, T::ONE],
        [-large, large, T::ONE],
        [-large, T::ONE, large],
        [T::ONE, -large, large],
    ] {
        assert_eq!(
            propagate_factor_covariance(&[gradient], &factor),
            Ok([[T::ONE]])
        );
        assert_eq!(propagate_covariance(&[gradient], &ones), Ok([[T::ONE]]));
    }
    // The Gram step: (L, 1)·(L, 1) = L² + 1 rounds once, to L² here.
    assert_eq!(
        propagate_factor_covariance(&[[T::ONE]], &[[large, T::ONE]]),
        Ok([[large * large]])
    );
}

#[test]
fn cancellation_keeps_the_exact_residual() {
    cancellation::<f32>(16_777_216.0);
    cancellation::<f64>(9_007_199_254_740_992.0);
    cancellation::<F32>(16_777_216.0);
    cancellation::<F64>(9_007_199_254_740_992.0);
}

#[test]
fn products_that_overflow_alone_but_cancel_are_kept() {
    // J = [MAX, -MAX], L = [[2], [2]]: each product overflows, the exact
    // projection is 0, so the variance is 0 instead of a refusal.
    let jacobian = [[f64::MAX, -f64::MAX]];
    assert_eq!(
        propagate_factor_covariance(&jacobian, &[[2.0], [2.0]]),
        Ok([[0.0]])
    );
    // A genuinely out-of-range result is refused.
    assert_eq!(
        propagate_factor_covariance(&[[f64::MAX]], &[[2.0]]),
        Err(PropagationError::Overflow)
    );
}

#[test]
fn propagation_rejects_invalid_inputs() {
    use PropagationError::{Asymmetric, EmptyDimension, NonFinite, NotPositiveSemidefinite};
    assert_eq!(
        propagate_factor_covariance::<f64, 0, 1, 1>(&[[]], &[]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 0, 1>(&[], &[[1.0]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 1, 0>(&[[1.0]], &[[]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_covariance::<f64, 1, 0>(&[], &[[1.0]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance(&[[0.0_f64]], &[[f64::NAN]]),
        Err(NonFinite)
    );
    assert_eq!(
        propagate_covariance(&[[f64::INFINITY]], &[[1.0]]),
        Err(NonFinite)
    );
    assert_eq!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 0.5], [0.25, 1.0]]),
        Err(Asymmetric { row: 1, column: 0 })
    );
    assert_eq!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 0.0], [0.0, -1.0]]),
        Err(NotPositiveSemidefinite { index: 1 })
    );
    // Correlation 2: indefinite, refused at the second pivot.
    assert!(matches!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 2.0], [2.0, 1.0]]),
        Err(NotPositiveSemidefinite { .. })
    ));
    // Zero variance with nonzero covariance is indefinite too.
    assert!(matches!(
        validate_covariance(&[[0.0_f64, 1.0], [1.0, 0.0]]),
        Err(NotPositiveSemidefinite { .. })
    ));
}

#[test]
fn covariance_rank_allows_perfect_correlation() {
    // Rank 1: two inputs that are the same source.
    let rank = validate_covariance(&[[4.0_f64, 4.0], [4.0, 4.0]]).expect("PSD");
    assert_eq!(
        (rank.rank(), rank.dimension(), rank.is_full()),
        (1, 2, false)
    );
    // Rank 2 of 3: x3 = x1 + x2 for independent unit x1, x2.
    let rank =
        validate_covariance(&[[1.0_f64, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 2.0]]).expect("PSD");
    assert_eq!(rank.rank(), 2);
    assert!(
        validate_covariance(&[[2.0_f64, 1.0], [1.0, 2.0]])
            .expect("PD")
            .is_full()
    );
    assert_eq!(
        validate_covariance(&[[0.0_f64; 2]; 2])
            .expect("zero")
            .rank(),
        0
    );
}

#[test]
fn variance_budget_splits_the_total_into_signed_terms() {
    // g = [1, -2], C = [[4, 1], [1, 9]]: terms [[4, -2], [-2, 36]], total 36.
    let budget = variance_budget(&[1.0_f64, -2.0], &[[4.0, 1.0], [1.0, 9.0]]).expect("valid");
    assert_eq!(budget.terms(), &[[4.0, -2.0], [-2.0, 36.0]]);
    assert_eq!((budget.direct(0), budget.direct(1)), (4.0, 36.0));
    assert_eq!((budget.term(0, 1), budget.term(1, 0)), (-2.0, -2.0));
    assert_eq!((budget.share(0), budget.share(1)), (2.0, 34.0));
    assert_eq!(budget.total(), 36.0);
    assert_eq!(
        budget.total(),
        propagate_covariance(&[[1.0, -2.0]], &[[4.0, 1.0], [1.0, 9.0]]).expect("valid")[0][0]
    );
}

#[test]
fn propagation_allocates_nothing() {
    let (results, allocations) = measure(|| {
        (
            propagate_factor_covariance(&[[1.0_f64, -1.0]], &[[2.0], [-2.0]]),
            propagate_covariance(&[[1.0_f64, 2.0]], &[[4.0, 1.0], [1.0, 9.0]]),
            variance_budget(&[1.0_f64, 2.0], &[[4.0, 1.0], [1.0, 9.0]]).map(|b| b.total()),
        )
    });
    assert_eq!(results.0, Ok([[16.0]]));
    assert_eq!(results.1, Ok([[44.0]]));
    assert_eq!(results.2, Ok(44.0));
    assert_eq!(allocations, AllocationDelta::default());
}
