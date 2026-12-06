//! Independent mean-only public contract fixtures.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{CheckedMean, CheckedMoments, CovarianceError};

fn mean_contract<T: RealField>(exponent: i32) {
    let mut m = CheckedMean::<T>::default();
    assert!(m.is_empty());
    assert!(matches!(
        m.mean(),
        Err(CovarianceError::InsufficientSamples(_))
    ));
    let origin = T::ONE / T::EPSILON;
    let ((), allocations) = measure(|| {
        for value in [origin, origin + T::ONE, origin + T::ONE, origin + T::ONE] {
            m.update(value).expect("finite");
        }
    });
    assert_eq!(allocations, AllocationDelta::default());
    assert_eq!(m.count(), 4);
    assert_eq!(m.mean().expect("nonempty"), origin + T::ONE);

    // Exact dyadic mean is 2^(exponent-1). Its centered sum overflows.
    let large = T::ONE.scale_binary(exponent);
    let mut mean = CheckedMean::new();
    let mut moments = CheckedMoments::new();
    mean.update(T::ZERO).expect("finite");
    moments.update(T::ZERO).expect("finite");
    mean.update(large).expect("representable mean");
    assert_eq!(mean.mean().expect("nonempty"), large * T::from_f64(0.5));
    assert_eq!(moments.update(large), Err(CovarianceError::Unrepresentable));
}

#[test]
fn public_mean_only_preserves_range_all_four_scalars() {
    mean_contract::<f32>(80);
    mean_contract::<F32>(80);
    mean_contract::<f64>(600);
    mean_contract::<F64>(600);
    assert_eq!(size_of::<CheckedMean<f64>>(), 24);
}

#[test]
fn public_mean_rejections_are_transactional() {
    let mut m = CheckedMean::<f64>::new();
    m.update(f64::MAX).expect("finite");
    let prior = m;
    assert_eq!(
        m.update(f64::NAN),
        Err(CovarianceError::NonFiniteObservation { coordinate: 0 })
    );
    assert_eq!(m, prior);
    assert_eq!(m.update(-f64::MAX), Err(CovarianceError::Unrepresentable));
    assert_eq!(m, prior);
}
