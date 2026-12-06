//! Independent Saltelli denominator and transactional-row witnesses.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{CovarianceError, SobolIndices};

fn certified<T: RealField>() {
    // A=(10000001,10000002,10000003), exact M2=2. Only the
    // first recombination differs from A, by +1; B=1 there.
    // Hence first=1/2 and total=1/4. The legacy binary32 M2=1.
    let (report, allocations) = measure(|| {
        let mut estimator = SobolIndices::<T, 1>::new();
        for (base, recombined) in [
            (10_000_001.0, 10_000_002.0),
            (10_000_002.0, 10_000_002.0),
            (10_000_003.0, 10_000_003.0),
        ] {
            estimator
                .update(T::from_f64(base), T::ONE, &[T::from_f64(recombined)])
                .expect("finite row");
        }
        estimator.report().expect("three rows")
    });
    assert_eq!(report.sample_count(), 3);
    assert_eq!(report.first_order(), &[T::from_f64(0.5)]);
    assert_eq!(report.total_order(), &[T::from_f64(0.25)]);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn sobol_certified_denominator_all_four_scalars() {
    certified::<f32>();
    certified::<f64>();
    certified::<F32>();
    certified::<F64>();
}

#[test]
fn sobol_rejects_invalid_rows_transactionally() {
    let mut estimator = SobolIndices::<f64, 1, 2>::new();
    estimator
        .update_outputs(&[0.0, 0.0], &[0.0, 0.0], &[[0.0], [0.0]])
        .expect("finite row");
    let before = estimator;
    for (a, b, c) in [
        ([1.0, f64::NAN], [1.0, 1.0], [[1.0], [1.0]]),
        ([1.0, 1.0], [1.0, f64::INFINITY], [[1.0], [1.0]]),
        ([1.0, 1.0], [1.0, 1.0], [[1.0], [f64::NAN]]),
    ] {
        assert_eq!(
            estimator.update_outputs(&a, &b, &c),
            Err(CovarianceError::NonFiniteObservation { coordinate: 1 })
        );
        assert_eq!(estimator, before);
    }
    // The second output's base centered sum is unrepresentable.
    assert_eq!(
        estimator.update_outputs(&[1.0, 1e200], &[1.0, 1.0], &[[1.0], [1e200]]),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(estimator, before);
    // Base moments fit, but a recombined response's squared defect does not.
    assert_eq!(
        estimator.update_outputs(&[1.0, 1.0], &[1.0, 1.0], &[[1.0], [1e200]]),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(estimator, before);
    estimator
        .update_outputs(&[1.0, 1.0], &[1.0, 1.0], &[[1.0], [1.0]])
        .expect("valid row after rejection");
    assert_eq!(estimator.report().expect("two rows").sample_count(), 2);
}
