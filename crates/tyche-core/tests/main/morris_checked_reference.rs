//! Independent sample Morris statistics and transactional update witnesses.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{CovarianceError, MorrisScreening, OnlineEstimator};

fn certified<T: RealField>() {
    // The two exact effects o-1 and o+1 have mean o and sample SD sqrt(2).
    // Their negatives have mean -o, absolute mean o, and the same SD.
    let origin = T::ONE / T::EPSILON;
    let (report, allocations) = measure(|| {
        let mut screening = MorrisScreening::<T, 2>::new();
        for offset in [-T::ONE, T::ONE] {
            let effect = origin + offset;
            screening.update(&[effect, -effect]).expect("valid effect");
        }
        screening.report().expect("two effects")
    });
    assert_eq!(report.effect_count(), 2);
    assert_eq!(report.mu(), &[origin, -origin]);
    assert_eq!(report.mu_star(), &[origin, origin]);
    assert_eq!(report.sigma(), &[(T::ONE + T::ONE).sqrt(); 2]);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn morris_sample_translation_all_four_scalars() {
    certified::<f32>();
    certified::<f64>();
    certified::<F32>();
    certified::<F64>();
}

#[test]
fn morris_invalid_late_output_is_transactional() {
    let mut screening = MorrisScreening::<f64, 1, 2>::new();
    screening
        .update_outputs(&[[1.0], [2.0]])
        .expect("valid effect");
    let before = screening;
    assert_eq!(
        screening.update_outputs(&[[3.0], [f64::NAN]]),
        Err(CovarianceError::NonFiniteObservation { coordinate: 1 })
    );
    assert_eq!(screening, before);
    assert_eq!(
        screening.update_outputs(&[[3.0], [1e200]]),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(screening, before);
    screening
        .update_outputs(&[[3.0], [-2.0]])
        .expect("valid effect");
    let report = screening.report().expect("two effects");
    assert_eq!(
        report.mu_by_output().map(|r| r.map(f64::to_bits)),
        [[2.0_f64.to_bits()], [0.0_f64.to_bits()]]
    );
    assert_eq!(
        report.mu_star_by_output().map(|r| r.map(f64::to_bits)),
        [[2.0_f64.to_bits()]; 2]
    );
    assert_eq!(
        report.sigma_by_output().map(|r| r.map(f64::to_bits)),
        [[2.0_f64.sqrt().to_bits()], [8.0_f64.sqrt().to_bits()]]
    );
}

#[test]
fn morris_sd_survives_variance_underflow_and_constant_raw_square_overflow() {
    let mut tiny = MorrisScreening::<f64, 1>::new();
    let scale = 2.0_f64.powi(-537);
    for value in [-scale, scale, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] {
        tiny.update(&[value]).expect("valid effect");
    }
    // Exact centered sum = 2^-1073. Dividing by seven underflows,
    // but its sample standard deviation is sqrt(2/7) * scale.
    let expected = (2.0_f64 / 7.0).sqrt() * scale;
    let sigma = tiny.report().expect("eight effects").sigma()[0];
    assert!((sigma / expected - 1.0).abs() <= 4.0 * f64::EPSILON);

    let mut constant = MorrisScreening::<f64, 1>::new();
    for _ in 0..2 {
        constant.update(&[f64::MAX]).expect("constant effect");
    }
    let report = constant.report().expect("two effects");
    assert_eq!(report.mu()[0].to_bits(), f64::MAX.to_bits());
    assert_eq!(report.mu_star()[0].to_bits(), f64::MAX.to_bits());
    assert_eq!(report.sigma()[0].to_bits(), 0.0_f64.to_bits());
}

#[test]
fn morris_sample_spread_for_four_signed_trajectories() {
    let mut screening = MorrisScreening::<f64, 1>::new();
    for effect in [-3.0, -1.0, 1.0, 3.0] {
        screening.update(&[effect]).expect("valid effect");
    }
    let report = screening.report().expect("four effects");
    // Exact mean = 0, absolute mean = 2, and centered sum = 20.
    assert!(report.mu()[0].abs() < f64::EPSILON);
    assert!((report.mu_star()[0] - 2.0).abs() < f64::EPSILON);
    let expected = (20.0_f64 / 3.0).sqrt();
    assert!(
        (report.sigma()[0] - expected).abs() <= 4.0 * f64::EPSILON,
        "Morris sigma is {}, expected sample sigma {expected}",
        report.sigma()[0]
    );
}

#[test]
fn morris_report_requires_two_and_unchecked_finish_preserves_singleton() {
    let mut screening = MorrisScreening::<f64, 1>::new();
    screening.update(&[-3.0]).expect("valid effect");
    assert!(screening.report().is_err());
    let unchecked = OnlineEstimator::finish(screening);
    assert_eq!(unchecked.effect_count(), 1);
    assert_eq!(unchecked.mu()[0].to_bits(), (-3.0_f64).to_bits());
    assert_eq!(unchecked.mu_star()[0].to_bits(), 3.0_f64.to_bits());
    assert_eq!(unchecked.sigma()[0].to_bits(), 0.0_f64.to_bits());
}
