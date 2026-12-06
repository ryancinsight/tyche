//! Independent scalar moment oracles and transactional failure laws.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::CheckedMoments;
use tyche_core::{CovarianceError, InsufficientSamples, PopulationVariance, SampleVariance};

fn certified<T: RealField>() {
    // NIST NumAcc1: exact input integers, mean 10000002, sample SD 1.
    let tolerance = T::from_f64(8.0) * T::EPSILON;
    for offsets in [
        [0.0, -1.0, 1.0],
        [0.0, 1.0, -1.0],
        [-1.0, 0.0, 1.0],
        [-1.0, 1.0, 0.0],
        [1.0, 0.0, -1.0],
        [1.0, -1.0, 0.0],
    ] {
        let mut whole = CheckedMoments::<T>::new();
        let mut left = CheckedMoments::<T>::new();
        let mut right = CheckedMoments::<T>::new();
        for (i, offset) in offsets.into_iter().enumerate() {
            let x = T::from_f64(10_000_002.0 + offset);
            whole.update(x).expect("finite");
            if i == 0 {
                left.update(x).expect("finite");
            } else {
                right.update(x).expect("finite");
            }
        }
        left.merge(right).expect("representable");
        for m in [whole, left] {
            assert_eq!(m.count(), 3);
            assert_eq!(m.mean().expect("defined"), T::from_f64(10_000_002.0));
            assert!((m.centered_sum() - T::from_f64(2.0)).abs() <= tolerance);
            assert!((m.variance::<SampleVariance>().expect("defined") - T::ONE).abs() <= tolerance);
            assert!(
                (m.standard_deviation::<SampleVariance>().expect("defined") - T::ONE).abs()
                    <= tolerance
            );
        }
    }
}

#[test]
fn scalar_numacc1_all_four_types() {
    certified::<f32>();
    certified::<f64>();
    certified::<F32>();
    certified::<F64>();
}

#[test]
fn scalar_checked_state_and_denominators() {
    let mut m = CheckedMoments::<f64>::new();
    assert!(m.is_empty());
    assert_eq!(
        m.mean(),
        Err(CovarianceError::InsufficientSamples(
            InsufficientSamples::new(1, 0)
        ))
    );
    m.update(3.0).expect("finite");
    assert_eq!(
        m.variance::<PopulationVariance>()
            .expect("defined")
            .to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        m.variance::<SampleVariance>(),
        Err(CovarianceError::InsufficientSamples(
            InsufficientSamples::new(2, 1)
        ))
    );
    let before = m;
    assert_eq!(
        m.update(f64::NAN),
        Err(CovarianceError::NonFiniteObservation { coordinate: 0 })
    );
    assert_eq!(m.update(1e200), Err(CovarianceError::Unrepresentable));
    assert_eq!(m, before);
    let mut constant = CheckedMoments::<f64>::new();
    constant.update(0.0).expect("finite");
    for _ in 0..63 {
        constant.merge(constant).expect("count fits");
    }
    let before = constant;
    assert_eq!(
        constant.merge(constant),
        Err(CovarianceError::CountOverflow)
    );
    assert_eq!(constant, before);
}

#[test]
fn scalar_allocation_free_and_layout_matches_covariance() {
    let (m, allocations) = measure(|| {
        let mut m = CheckedMoments::<f64>::new();
        for x in [1.0, 3.0, 5.0, 7.0] {
            m.update(x).expect("finite");
        }
        assert_eq!(
            m.variance::<PopulationVariance>()
                .expect("defined")
                .to_bits(),
            5.0_f64.to_bits()
        );
        m
    });
    assert_eq!(m.mean().expect("defined").to_bits(), 4.0_f64.to_bits());
    assert_eq!(allocations, AllocationDelta::default());
    assert_eq!(
        core::mem::size_of::<CheckedMoments<f64>>(),
        core::mem::size_of::<tyche_core::Covariance<f64, 1>>()
    );
}

fn root_range<T: RealField>(exponent: i32) {
    // Two opposite observations and zeros give centered sum 2*s^2.
    // Both denominators are eight: population n=8, sample n-1=8.
    // The exact root is s/2 even when the variance rounds to zero.
    let s = T::ONE.scale_binary(exponent);
    let expected = s.scale_binary(-1);
    let mut moments = CheckedMoments::<T>::new();
    moments.update(-s).expect("finite");
    moments.update(s).expect("finite");
    for _ in 0..6 {
        moments.update(T::ZERO).expect("finite");
    }
    assert_eq!(
        moments.variance::<PopulationVariance>(),
        Err(CovarianceError::Unrepresentable)
    );
    let (root, allocations) = measure(|| {
        moments
            .standard_deviation::<PopulationVariance>()
            .expect("representable population root")
    });
    assert_eq!(allocations, AllocationDelta::default());
    assert_eq!(root, expected);
    moments.update(T::ZERO).expect("finite");
    assert_eq!(
        moments.variance::<SampleVariance>(),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(
        moments
            .standard_deviation::<SampleVariance>()
            .expect("representable sample root"),
        expected
    );
}

#[test]
fn standard_deviation_survives_variance_underflow() {
    root_range::<f32>(-75);
    root_range::<F32>(-75);
    root_range::<f64>(-537);
    root_range::<F64>(-537);
}
