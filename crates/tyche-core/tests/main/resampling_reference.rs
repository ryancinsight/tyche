//! Independently enumerated bootstrap interval witnesses.

use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::OrderError;
use tyche_core::uncertainty::{BootstrapIntervalError, BootstrapIntervalPolicy};

fn quarter() -> BootstrapIntervalPolicy {
    BootstrapIntervalPolicy::new(1, NonZeroU64::new(4).expect("positive"))
        .expect("valid tail")
}

fn enumerated<T: RealField>() {
    // Exhaust all four ordered samples of size two from {0, 2}.
    // Means: 0, 1, 1, 2; exact type-1 ranks 1 and 3 at p=1/4,3/4.
    let population = [0.0, 2.0];
    let mut means = [0.0; 4];
    for (i, a) in population.into_iter().enumerate() {
        for (j, b) in population.into_iter().enumerate() {
            means[2 * i + j] = (a + b) / 2.0;
        }
    }
    let values = means.map(T::from_f64);
    let original = values;
    let ((percentile, basic), allocations) = measure(|| {
        (
            quarter().percentile(&values).expect("finite"),
            quarter().basic(T::ONE, &values).expect("finite"),
        )
    });
    assert_eq!(percentile.lower(), T::ZERO);
    assert_eq!(percentile.upper(), T::ONE);
    assert_eq!(basic.lower(), T::ONE);
    assert_eq!(basic.upper(), T::from_f64(2.0));
    assert_eq!(values, original);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn enumerated_bootstrap_interval() {
    enumerated::<f32>();
    enumerated::<f64>();
    enumerated::<F32>();
    enumerated::<F64>();
}

#[test]
fn bootstrap_interval_rejects_invalid_input() {
    let four = NonZeroU64::new(4).expect("positive");
    for numerator in [0, 2, 3, 4, u64::MAX] {
        assert_eq!(
            BootstrapIntervalPolicy::new(numerator, four),
            Err(BootstrapIntervalError::InvalidTailProbability)
        );
    }
    assert_eq!(
        quarter().percentile::<f64>(&[]),
        Err(BootstrapIntervalError::Replicates(OrderError::Empty))
    );
    assert_eq!(
        quarter().percentile(&[2.0_f64, 1.0]),
        Err(BootstrapIntervalError::Replicates(OrderError::Unsorted {
            index: 1
        }))
    );
    assert_eq!(
        quarter().percentile(&[1.0_f64, f64::NAN]),
        Err(BootstrapIntervalError::Replicates(OrderError::NonFinite {
            index: 1
        }))
    );
    assert_eq!(
        quarter().basic(f64::NAN, &[1.0]),
        Err(BootstrapIntervalError::NonFiniteEstimate)
    );
}

#[test]
fn basic_interval_does_not_double_large_estimate() {
    let large = f64::MAX;
    let interval = quarter().basic(large, &[large; 4]).expect("finite");
    assert_eq!(interval.lower().to_bits(), large.to_bits());
    assert_eq!(interval.upper().to_bits(), large.to_bits());
    assert_eq!(
        quarter().basic(large, &[-large; 4]),
        Err(BootstrapIntervalError::Unrepresentable)
    );
}
