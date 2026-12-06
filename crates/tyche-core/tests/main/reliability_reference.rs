//! Independent reliability-weighted estimators and failure laws.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{ReliabilityError, ReliabilityMoments};

fn near<T: RealField>(actual: T, expected: f64) {
    let target = T::from_f64(expected);
    let bound = T::from_f64(32.0) * T::EPSILON * (T::ONE + target.abs());
    assert!((actual - target).abs() <= bound);
}

fn reference<T: RealField>() {
    // Weights (1,2,3), values (1,4,7): W=6, Q=14, mean=5, S=30.
    // Reliability denominator W-Q/W=11/3; effective count W²/Q=18/7.
    for scale in [2.0_f64.powi(-20), 1.0, 2.0_f64.powi(20)] {
        let mut whole = ReliabilityMoments::<T>::new();
        let mut left = ReliabilityMoments::<T>::new();
        let mut right = ReliabilityMoments::<T>::new();
        for (i, (x, w)) in [(1.0, 1.0), (4.0, 2.0), (7.0, 3.0)].into_iter().enumerate() {
            whole
                .update(T::from_f64(x), T::from_f64(w * scale))
                .expect("valid");
            if i == 0 {
                left.update(T::from_f64(x), T::from_f64(w * scale))
                    .expect("valid");
            } else {
                right
                    .update(T::from_f64(x), T::from_f64(w * scale))
                    .expect("valid");
            }
        }
        left.merge(right).expect("valid");
        for m in [whole, left] {
            assert_eq!(m.count(), 3);
            near(m.mean().expect("defined"), 5.0);
            near(m.population_variance().expect("defined"), 5.0);
            near(m.reliability_variance().expect("defined"), 90.0 / 11.0);
            near(m.effective_sample_size().expect("defined"), 18.0 / 7.0);
        }
    }
}

#[test]
fn reliability_reference_all_four_scalars() {
    reference::<f32>();
    reference::<f64>();
    reference::<F32>();
    reference::<F64>();
}

#[test]
fn reliability_denominator_survives_dominant_weight() {
    // W rounds to the dominant weight in f32. Direct W-Q/W becomes zero.
    // For two positive weights, reliability variance is (x1-x2)^2/2,
    // irrespective of their ratio.
    for rows in [
        [(1.0_f32, 1.0), (3.0, 16_777_216.0)],
        [(3.0, 16_777_216.0), (1.0, 1.0)],
    ] {
        let mut m = ReliabilityMoments::new();
        for (x, w) in rows {
            m.update(x, w).expect("valid");
        }
        near(m.reliability_variance().expect("defined"), 2.0);
    }
}

#[test]
fn reliability_invalid_and_allocation_free() {
    let mut m = ReliabilityMoments::<f64>::new();
    assert!(m.mean().is_err());
    m.update(1.0, 3.0).expect("valid");
    assert!(m.reliability_variance().is_err());
    assert_eq!(
        m.population_variance().expect("defined").to_bits(),
        0.0_f64.to_bits()
    );
    let before = m;
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(m.update(2.0, weight), Err(ReliabilityError::InvalidWeight));
        assert_eq!(m, before);
    }
    assert!(m.update(f64::NAN, 1.0).is_err());
    assert_eq!(m, before);
    let (variance, allocations) = measure(|| {
        m.update(5.0, 1.0).expect("valid");
        m.reliability_variance().expect("defined")
    });
    near(variance, 8.0);
    assert_eq!(allocations, AllocationDelta::default());
    let mut large = ReliabilityMoments::<f64>::new();
    large.update(1.0, f64::MAX).expect("valid");
    let before = large;
    assert!(large.merge(large).is_err());
    assert_eq!(large, before);
}
