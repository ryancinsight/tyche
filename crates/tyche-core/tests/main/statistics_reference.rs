//! Independent public scalar and covariance milestone fixtures.

use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{CheckedMoments, ReliabilityMoments, SortedSample};
use tyche_core::{Covariance, CovarianceError, PopulationVariance, SampleVariance};

fn reference<T: RealField>() {
    let tolerance = T::from_f64(32.0) * T::EPSILON;
    // NIST NumAcc1: exact mean 10000002, sample variance 1.
    let mut certified = CheckedMoments::<T>::new();
    for value in [10_000_001.0, 10_000_002.0, 10_000_003.0] {
        certified.update(T::from_f64(value)).expect("finite");
    }
    assert_eq!(
        certified.mean().expect("defined"),
        T::from_f64(10_000_002.0)
    );
    assert!(
        (certified.variance::<SampleVariance>().expect("defined") - T::ONE).abs() <= tolerance
    );

    // Literal expansion: (1,5),(1,5),(1,5),(5,-3).
    // Mean (2,3), centered sum [[12,-24],[-24,48]].
    let mut scalar = CheckedMoments::<T>::new();
    let mut covariance = Covariance::<T, 2>::new();
    let three = NonZeroU64::new(3).expect("positive");
    scalar.update_frequency(T::ONE, three).expect("finite");
    scalar.update(T::from_f64(5.0)).expect("finite");
    covariance
        .update_frequency(&[T::ONE, T::from_f64(5.0)], three)
        .expect("finite");
    covariance
        .update(&[T::from_f64(5.0), T::from_f64(-3.0)])
        .expect("finite");
    assert_eq!(scalar.count(), 4);
    assert_eq!(covariance.count(), 4);
    assert_eq!(scalar.mean().expect("defined"), T::from_f64(2.0));
    assert_eq!(
        covariance.mean().expect("defined"),
        [T::from_f64(2.0), T::from_f64(3.0)]
    );
    assert_eq!(
        scalar.variance::<SampleVariance>().expect("defined"),
        T::from_f64(4.0)
    );
    assert_eq!(
        covariance.covariance::<SampleVariance>().expect("defined"),
        [[4.0, -8.0], [-8.0, 16.0]].map(|row| row.map(T::from_f64))
    );

    // Fixed reliability weights (1,2,3), observations (1,4,7):
    // mean=5, weighted squared sum=30, denominator=11/3.
    let mut weighted = ReliabilityMoments::<T>::new();
    for (value, weight) in [(1.0, 1.0), (4.0, 2.0), (7.0, 3.0)] {
        weighted
            .update(T::from_f64(value), T::from_f64(weight))
            .expect("finite");
    }
    assert!((weighted.mean().expect("defined") - T::from_f64(5.0)).abs() <= tolerance);
    assert!(
        (weighted.population_variance().expect("defined") - T::from_f64(5.0)).abs()
            <= tolerance * T::from_f64(5.0)
    );
    assert!(
        (weighted.reliability_variance().expect("defined") - T::from_f64(90.0 / 11.0)).abs()
            <= tolerance * T::from_f64(9.0)
    );

    let values = [-8.0, -2.0, -2.0, 4.0, 9.0, 12.0, 20.0, 100.0].map(T::from_f64);
    let sorted = SortedSample::new(&values).expect("sorted");
    assert_eq!(sorted.median(), T::from_f64(6.5));
    assert_eq!(sorted.empirical_iqr().expect("finite"), T::from_f64(14.0));
    assert_eq!(
        sorted.median_absolute_deviation().expect("finite"),
        T::from_f64(8.5)
    );
}

#[test]
fn certified_moments_and_covariance() {
    let ((), allocations) = measure(|| {
        reference::<f32>();
        reference::<f64>();
        reference::<F32>();
        reference::<F64>();
    });
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn scalar_frequency_count_overflow_is_transactional() {
    let mut moments = CheckedMoments::<f64>::new();
    moments
        .update_frequency(3.0, NonZeroU64::new(u64::MAX).expect("positive"))
        .expect("finite constant group");
    assert_eq!(moments.count(), u64::MAX);
    assert_eq!(
        moments
            .variance::<PopulationVariance>()
            .expect("defined")
            .to_bits(),
        0.0_f64.to_bits()
    );
    let before = moments;
    assert_eq!(moments.update(3.0), Err(CovarianceError::CountOverflow));
    assert_eq!(moments, before);
    assert_eq!(
        moments.update_frequency(f64::NAN, NonZeroU64::MIN),
        Err(CovarianceError::NonFiniteObservation { coordinate: 0 })
    );
    assert_eq!(moments, before);
}
