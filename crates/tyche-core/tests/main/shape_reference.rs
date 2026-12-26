//! Independent population shape witnesses.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{ShapeError, sample_shape};

fn analytic<T: RealField>() {
    // 0,0,0,4: mean 1; central moments 3,6,21.
    // g1 = 2/sqrt(3); g2 = -2/3 (excess).
    // Independent rational interval propagation bounds the forward error
    // of all permutations of the three four-point fixtures by 1536 eps
    // before reference conversion (binary32 and binary64). Use 2048 eps
    // as a conservative theoretical envelope. The 128-eps regression guard
    // is intentionally tighter: independent binary32/64 emulation found
    // maximum absolute errors below 3 eps for these fixed fixtures.
    let tolerance = T::from_f64(128.0) * T::EPSILON;
    for values in [
        [0.0, 0.0, 0.0, 4.0],
        [4.0, 0.0, 0.0, 0.0],
        [0.0, 4.0, 0.0, 0.0],
        [0.0, 0.0, 4.0, 0.0],
        [10_000_000.0, 10_000_000.0, 10_000_000.0, 10_000_004.0],
    ] {
        let report = sample_shape(&values.map(T::from_f64)).expect("nonconstant");
        assert!((report.skewness() - T::from_f64(2.0 / 3.0_f64.sqrt())).abs() <= tolerance);
        assert!((report.excess_kurtosis() - T::from_f64(-2.0 / 3.0)).abs() <= tolerance);
    }
    let report = sample_shape(&[-2.0, -1.0, 1.0, 2.0].map(T::from_f64)).expect("nonconstant");
    assert!(report.skewness().abs() <= tolerance);
    assert!((report.excess_kurtosis() - T::from_f64(-1.64)).abs() <= tolerance);
    let reflected = sample_shape(&[0.0, 0.0, 0.0, -4.0].map(T::from_f64)).expect("nonconstant");
    assert!((reflected.skewness() + T::from_f64(2.0 / 3.0_f64.sqrt())).abs() <= tolerance);
    assert!((reflected.excess_kurtosis() - T::from_f64(-2.0 / 3.0)).abs() <= tolerance);
}

#[test]
fn population_shape_all_four_scalars() {
    analytic::<f32>();
    analytic::<f64>();
    analytic::<F32>();
    analytic::<F64>();
}

#[test]
fn shape_scale_and_invalid_contract() {
    for scale in [2.0_f64.powi(-500), 2.0_f64.powi(500), f64::from_bits(1)] {
        let shape = sample_shape(&[0.0, 0.0, 0.0, 4.0 * scale]).expect("normalized");
        assert!((shape.skewness() - 2.0 / 3.0_f64.sqrt()).abs() <= 128.0 * f64::EPSILON);
        assert!((shape.excess_kurtosis() + 2.0 / 3.0).abs() <= 128.0 * f64::EPSILON);
    }
    assert_eq!(
        sample_shape::<f64>(&[]).err(),
        Some(ShapeError::InsufficientSamples)
    );
    assert_eq!(
        sample_shape(&[1.0_f64]).err(),
        Some(ShapeError::InsufficientSamples)
    );
    assert_eq!(
        sample_shape(&[2.0_f64, 2.0]).err(),
        Some(ShapeError::Constant)
    );
    assert_eq!(
        sample_shape(&[1.0_f64, f64::NAN]).err(),
        Some(ShapeError::NonFinite { index: 1 })
    );
    assert_eq!(
        sample_shape(&[-f64::MAX, f64::MAX, f64::NAN]).err(),
        Some(ShapeError::NonFinite { index: 2 })
    );
}

#[test]
fn shape_allocates_nothing() {
    let data = [0.0_f64, 0.0, 0.0, 4.0];
    let (report, allocations) = measure(|| sample_shape(&data).expect("finite"));
    assert!(report.skewness() > 1.0);
    assert_eq!(allocations, AllocationDelta::default());
    let extremes = [-f64::MAX, 0.0, f64::MAX];
    let (report, allocations) = measure(|| sample_shape(&extremes).expect("finite"));
    assert!(report.skewness().abs() <= 128.0 * f64::EPSILON);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn shape_is_defined_when_finite_extremes_span_more_than_max() {
    for values in [
        [-f64::MAX, 0.0, f64::MAX],
        [0.0, f64::MAX, -f64::MAX],
        [f64::MAX, 0.0, -f64::MAX],
    ] {
        // Uniformly weighted {-1, 0, 1}: variance 2/3, fourth moment 2/3.
        let report = sample_shape(&values).expect("finite dimensionless shape");
        assert!(report.skewness().abs() <= 128.0 * f64::EPSILON);
        assert!((report.excess_kurtosis() + 1.5).abs() <= 128.0 * f64::EPSILON);
    }
    let asymmetric = sample_shape(&[-f64::MAX, -f64::MAX, -f64::MAX, f64::MAX])
        .expect("finite dimensionless shape");
    assert!((asymmetric.skewness() - 2.0 / 3.0_f64.sqrt()).abs() <= 128.0 * f64::EPSILON);
    assert!((asymmetric.excess_kurtosis() + 2.0 / 3.0).abs() <= 128.0 * f64::EPSILON);
    let pair = sample_shape(&[-f32::MAX, f32::MAX]).expect("finite dimensionless shape");
    assert!(pair.skewness().abs() <= 128.0 * f32::EPSILON);
    assert!((pair.excess_kurtosis() + 2.0).abs() <= 128.0 * f32::EPSILON);
}

#[test]
fn shape_accepts_every_order_after_extreme_cancellation() {
    fn check<T: RealField>(maximum: f64) {
        let a = -maximum;
        let b = 1.0;
        let c = maximum;
        let tol = T::from_f64(128.0) * T::EPSILON;
        for values in [
            [a, b, c],
            [a, c, b],
            [b, a, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
        ] {
            // At native precision the shape of {-MAX, 1, MAX} agrees with {-1, 0, 1}.
            let report =
                sample_shape(&values.map(T::from_f64)).expect("finite dimensionless shape");
            assert!(report.skewness().abs() <= tol);
            assert!((report.excess_kurtosis() + T::from_f64(1.5)).abs() <= tol);
        }
    }
    check::<f32>(f64::from(f32::MAX));
    check::<f64>(f64::MAX);
    check::<F32>(f64::from(f32::MAX));
    check::<F64>(f64::MAX);
}
