//! Invariants of independent constant-velocity filtering.

use tyche_core::uncertainty::kalman::{
    AxisCovariance, ConstantVelocityKalman, KalmanError, Motion,
};
use tyche_core::{ConstantVelocityKalmanConfig, validate_covariance};

#[test]
fn exact_one_step_and_singular_limit() {
    // dt=2, q=1, R=1. P- = [[9,6],[6,5]], S=10.
    let initial = AxisCovariance::new([[1.0_f64, 0.0], [0.0, 1.0]]).expect("identity");
    let cfg = ConstantVelocityKalmanConfig::try_new(1.0, 1.0, 1.0).expect("config");
    let mut next =
        ConstantVelocityKalman::try_new([0.0_f64, 3.0], [1.0, 0.0], cfg).expect("filter");
    next.step(2.0, [12.0, 3.0], 1.0).expect("step");
    assert_eq!(
        next.position().map(f64::to_bits),
        [11.0_f64, 3.0].map(f64::to_bits)
    );
    assert_eq!(
        next.velocity().map(f64::to_bits),
        [7.0_f64, 0.0].map(f64::to_bits)
    );
    for (&value, expected) in next
        .covariance()
        .rows()
        .iter()
        .flatten()
        .zip([0.9, 0.6, 0.6, 1.4])
    {
        assert!((value - expected).abs() < 1e-14);
    }
    let exact = initial.observe(0.0).expect("first").posterior();
    assert_eq!(
        exact.observe(0.0).expect_err("singular"),
        KalmanError::Innovation
    );
    let small = initial.observe(1e-25).expect("near exact").posterior();
    assert!((small.rows()[0][0] / 1e-25 - 1.0).abs() < 1e-14);
}

#[test]
fn guards_and_repeated_single_precision_steps() {
    let mut block = AxisCovariance::new([[1.0_f32, 0.0], [0.0, 1.0]]).expect("prior");
    for dt in [0.0, -1.0, f32::NAN, f32::INFINITY] {
        assert_eq!(
            block.step(dt, 1.0, 1.0).expect_err("time"),
            KalmanError::InvalidStep
        );
    }
    for noise in [-1.0, f32::NAN, f32::INFINITY] {
        assert!(block.step(1.0, noise, 1.0).is_err());
        assert!(block.step(1.0, 1.0, noise).is_err());
    }
    assert!(AxisCovariance::new([[1.0, 2.0], [2.0, 1.0]]).is_err());
    assert!(AxisCovariance::new([[1.0, 0.5], [0.0, 1.0]]).is_err());
    let state = Motion {
        position: [0.0; 3],
        velocity: [0.0; 3],
    };
    assert!(
        block
            .observe(1.0)
            .expect("observe")
            .apply(state, [0.0, 0.0, f32::NAN])
            .is_err()
    );
    for index in 0..50_000 {
        let dt = [0.0001, 0.01, 0.2][index % 3];
        block = block.step(dt, 0.01, 1e-8).expect("step").posterior();
        let _ = validate_covariance(block.rows()).expect("PSD");
        assert_eq!(block.rows()[0][1].to_bits(), block.rows()[1][0].to_bits());
    }
    assert_eq!(core::mem::size_of::<AxisCovariance<f64>>(), 32);
    assert_eq!(core::mem::size_of::<Motion<f64, 3>>(), 48);
}

#[test]
fn discrete_noise_and_separate_prediction() {
    let cfg = ConstantVelocityKalmanConfig::try_new(4.0, 0.0, 0.0).expect("config");
    let mut fused =
        ConstantVelocityKalman::try_new([0.0_f64; 3], [1.0, 2.0, -1.0], cfg).expect("filter");
    let mut split = fused;
    split.predict(0.5).expect("prediction");
    let exact: [[f64; 2]; 2] = [[0.0625, 0.25], [0.25, 1.0]];
    assert_eq!(
        split.covariance().rows().map(|r| r.map(f64::to_bits)),
        exact.map(|r| r.map(f64::to_bits))
    );
    let values = [1.0, 2.0, 0.0];
    split.update_position(values, 0.5).expect("measurement");
    fused.step(0.5, values, 0.5).expect("combined");
    let a = split.covariance();
    let b = fused.covariance();
    for (lhs, rhs) in split
        .position()
        .iter()
        .chain(split.velocity())
        .chain(a.rows().as_flattened())
        .zip(
            fused
                .position()
                .iter()
                .chain(fused.velocity())
                .chain(b.rows().as_flattened()),
        )
    {
        assert!((lhs - rhs).abs() < 1e-14);
    }
    let before = fused;
    assert!(fused.predict(f64::MAX).is_err());
    assert!(fused.step(0.1, [0.0, 0.0, f64::NAN], 0.5).is_err());
    assert_eq!(fused, before);
}
