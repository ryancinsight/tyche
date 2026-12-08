//! Independent integer covariance and shared-source propagation witnesses.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::uncertainty::{FactorPropagationError, propagate_factor_covariance};

fn exact_matrix<T: RealField>() {
    // L Lᵀ = [[4, 1], [1, 9]]. Independently contracting J C Jᵀ gives
    // [[44, -1], [-1, 39]], without using the candidate factor algorithm.
    let factor = [
        [1.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ]
    .map(|row| row.map(T::from_f64));
    let jacobian = [[1.0, 2.0], [3.0, -1.0]].map(|row| row.map(T::from_f64));
    let expected = [[44.0, -1.0], [-1.0, 39.0]].map(|row| row.map(T::from_f64));
    assert_eq!(
        propagate_factor_covariance(&jacobian, &factor).expect("finite integer contraction"),
        expected
    );

    // Equal standard uncertainty 2, with rho = +1, 0, -1.
    let gradient = [[T::ONE, -T::ONE]];
    for (factor, variance) in [
        ([[2.0, 0.0], [2.0, 0.0]], 0.0),
        ([[2.0, 0.0], [0.0, 2.0]], 8.0),
        ([[2.0, 0.0], [-2.0, 0.0]], 16.0),
    ] {
        let factor = factor.map(|row| row.map(T::from_f64));
        assert_eq!(
            propagate_factor_covariance(&gradient, &factor).expect("shared sources"),
            [[T::from_f64(variance)]]
        );
    }
}

#[test]
fn correlated_joint_output_covariance() {
    exact_matrix::<f32>();
    exact_matrix::<f64>();
    exact_matrix::<F32>();
    exact_matrix::<F64>();
}

#[test]
fn factor_propagation_rejects_invalid_or_unrepresentable_inputs() {
    use FactorPropagationError::{EmptyDimension, NonFinite, Unrepresentable};

    assert_eq!(
        propagate_factor_covariance::<f64, 0, 1, 1>(&[[]], &[]).err(),
        Some(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 0, 1>(&[], &[[1.0]]).err(),
        Some(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 1, 0>(&[[1.0]], &[[]]).err(),
        Some(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance(&[[0.0_f64]], &[[f64::NAN]]).err(),
        Some(NonFinite)
    );
    assert_eq!(
        propagate_factor_covariance(&[[f64::INFINITY]], &[[0.0]]).err(),
        Some(NonFinite)
    );
    assert_eq!(
        propagate_factor_covariance(&[[f64::MAX]], &[[2.0]]).err(),
        Some(Unrepresentable)
    );
    assert_eq!(
        propagate_factor_covariance(&[[1.0_f64]], &[[f64::MAX]]).err(),
        Some(Unrepresentable)
    );
    assert_eq!(
        propagate_factor_covariance(&[[1.0_f64]], &[[f64::from_bits(1)]]).err(),
        Some(Unrepresentable)
    );
}

#[test]
fn factor_propagation_allocates_nothing() {
    let (matrix, allocations) = measure(|| {
        propagate_factor_covariance(&[[1.0_f64, -1.0]], &[[2.0], [-2.0]])
            .expect("finite integer contraction")
    });
    assert_eq!(matrix[0][0].to_bits(), 16.0_f64.to_bits());
    assert_eq!(allocations, AllocationDelta::default());
}

fn lost_summand<T: RealField>(large: f64) {
    let large = T::from_f64(large);
    let factor = [[T::ONE], [T::ONE], [T::ONE]];
    // Exact dense covariance is the all-ones matrix; both orders have
    // exact variance 1, but native sequential addition yields zero.
    for gradient in [[large, T::ONE, -large], [T::ONE, large, -large]] {
        assert_eq!(
            propagate_factor_covariance(&[gradient], &factor),
            Err(FactorPropagationError::LostSummand)
        );
    }
    // The other four permutations retain the exact residual in binary32
    // and binary64, including the asymmetric spacing below a power of two.
    for gradient in [
        [large, -large, T::ONE],
        [-large, large, T::ONE],
        [-large, T::ONE, large],
        [T::ONE, -large, large],
    ] {
        assert_eq!(
            propagate_factor_covariance(&[gradient], &factor),
            Ok([[T::ONE]])
        );
    }
    // Also exercise absorption in the Gram contraction. Conservative
    // refusal is allowed even though large²+1 rounds to large².
    assert_eq!(
        propagate_factor_covariance(&[[T::ONE]], &[[large, T::ONE]]),
        Err(FactorPropagationError::LostSummand)
    );
}

#[test]
fn factor_propagation_refuses_absorbed_summands() {
    lost_summand::<f32>(16_777_216.0);
    lost_summand::<f64>(9_007_199_254_740_992.0);
    lost_summand::<F32>(16_777_216.0);
    lost_summand::<F64>(9_007_199_254_740_992.0);
}
