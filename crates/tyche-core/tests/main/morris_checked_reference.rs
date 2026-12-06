//! Independent population Morris statistics and transactional update witnesses.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{CovarianceError, MorrisScreening};

fn certified<T: RealField>() {
    // The two exact effects o-1 and o+1 have mean o and population SD 1.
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
    assert_eq!(report.sigma(), &[T::ONE, T::ONE]);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn morris_population_translation_all_four_scalars() {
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
        [[1.0_f64.to_bits()], [2.0_f64.to_bits()]]
    );
}
