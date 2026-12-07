//! Independent enumerated binary64 `BCa` reference.

use core::num::NonZeroU64;
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::ShapeError;
use tyche_core::uncertainty::{BootstrapIntervalError, BootstrapIntervalPolicy};

fn policy() -> BootstrapIntervalPolicy {
    BootstrapIntervalPolicy::new(1, NonZeroU64::new(40).expect("positive")).expect("valid")
}

#[test]
fn enumerated_bca_matches_independent_normal_adjustments() {
    // Exhaust 4^4 ordered resamples of [1,2,4,8]. Independent SciPy
    // 1.17 ndtri/ndtr reference: below=124, equal=24, above=108.
    // Jackknife means: 14/3,13/3,11/3,7/3. Type-1 ranks 14 and 254.
    let data = [1.0_f64, 2.0, 4.0, 8.0];
    let mut reps = [0.0_f64; 256];
    for (index, value) in reps.iter_mut().enumerate() {
        *value = (data[index / 64] + data[index / 16 % 4] + data[index / 4 % 4] + data[index % 4])
            * 0.25;
    }
    reps.sort_unstable_by(f64::total_cmp);
    let jackknife = [14.0 / 3.0, 13.0 / 3.0, 11.0 / 3.0, 7.0 / 3.0];
    let (result, allocations) = measure(|| policy().bca(3.75, &reps, &jackknife).expect("defined"));
    assert_eq!(allocations, AllocationDelta::default());
    for (actual, expected) in [
        (result.bias_correction, 0.078_412_412_733_112_2),
        (result.acceleration, 0.054_733_977_874_974_894),
        (result.adjusted_probabilities[0], 0.051_819_696_917_298_95),
        (result.adjusted_probabilities[1], 0.991_172_284_929_054_8),
    ] {
        assert!((actual - expected).abs() <= 128.0 * f64::EPSILON);
    }
    assert_eq!(result.interval.lower().to_bits(), 1.75_f64.to_bits());
    assert_eq!(result.interval.upper().to_bits(), 7.0_f64.to_bits());
}

#[test]
fn bca_rejects_degenerate_and_unresolved_adjustments() {
    let reps = [0.0_f64, 1.0, 2.0, 3.0];
    assert_eq!(
        policy().bca(1.5, &reps, &[1.0, 1.0, 1.0]),
        Err(BootstrapIntervalError::Jackknife(ShapeError::Constant))
    );
    assert_eq!(
        policy().bca(-1.0, &reps, &[0.0, 1.0, 2.0]),
        Err(BootstrapIntervalError::DegenerateBias)
    );
    assert_eq!(
        policy().bca(1.5, &reps, &[0.0, 1.0]),
        Err(BootstrapIntervalError::InsufficientJackknife)
    );
    assert_eq!(
        policy().bca(f64::NAN, &reps, &[0.0, 1.0, 2.0]),
        Err(BootstrapIntervalError::NonFiniteEstimate)
    );
    let tiny = BootstrapIntervalPolicy::new(1, NonZeroU64::new(u64::MAX).expect("positive"))
        .expect("valid rational tail");
    assert_eq!(
        tiny.bca(1.5, &reps, &[0.0, 1.0, 2.0]),
        Err(BootstrapIntervalError::SingularAdjustment)
    );
}

#[test]
fn zero_adjustment_retains_exact_rational_ranks() {
    // Exact probabilities 1/10 and 9/10 have ranks 1 and 9 for ten values.
    // Both rounded binary64 probabilities are strictly above those rationals,
    // and exact binary64 rank selection would instead choose ranks 2 and 10.
    let reps = [0.0_f64, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0];
    let policy =
        BootstrapIntervalPolicy::new(1, NonZeroU64::new(10).expect("positive")).expect("valid");
    let result = policy.bca(4.5, &reps, &[-1.0, 0.0, 1.0]).expect("defined");
    assert_eq!(result.bias_correction.to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.acceleration.abs().to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.interval.lower().to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.interval.upper().to_bits(), 8.0_f64.to_bits());
    assert_eq!(result.interval, policy.percentile(&reps).expect("defined"));
}
