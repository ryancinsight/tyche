//! Independent rational order-statistic witnesses.

use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{EmpiricalProbability, OrderError, SortedSample};

fn probability(numerator: u64, denominator: u64) -> EmpiricalProbability {
    EmpiricalProbability::new(
        numerator,
        NonZeroU64::new(denominator).expect("positive denominator"),
    )
    .expect("valid probability")
}

fn fixture<T: RealField>() {
    let values = [-8.0, -2.0, -2.0, 4.0, 9.0, 12.0, 20.0, 100.0].map(T::from_f64);
    let ((), allocations) = measure(|| {
        let sample = SortedSample::new(&values).expect("sorted");
        assert_eq!(sample.minimum(), T::from_f64(-8.0));
        assert_eq!(sample.maximum(), T::from_f64(100.0));
        // Exact rational ranks for eight observations: 1,2,4,6,8.
        for (n, d, expected) in [
            (0, 1, -8.0),
            (1, 4, -2.0),
            (1, 2, 4.0),
            (3, 4, 12.0),
            (1, 1, 100.0),
            (1_u64 << 63, u64::MAX, 9.0),
        ] {
            assert_eq!(
                sample.empirical_quantile(probability(n, d)),
                T::from_f64(expected)
            );
        }
        assert_eq!(sample.median(), T::from_f64(6.5));
        assert_eq!(sample.empirical_iqr().expect("finite"), T::from_f64(14.0));
        let constant = [T::ONE; 3];
        let sample = SortedSample::new(&constant).expect("sorted");
        assert_eq!(sample.median(), T::ONE);
        assert_eq!(sample.empirical_iqr().expect("finite"), T::ZERO);
    });
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn exact_ranks_and_robust_summaries_all_four_scalars() {
    fixture::<f32>();
    fixture::<f64>();
    fixture::<F32>();
    fixture::<F64>();
}

#[test]
fn validation_and_extreme_midpoints() {
    assert_eq!(SortedSample::<f64>::new(&[]).err(), Some(OrderError::Empty));
    assert_eq!(
        SortedSample::new(&[0.0_f64, f64::NAN]).err(),
        Some(OrderError::NonFinite { index: 1 })
    );
    assert_eq!(
        SortedSample::new(&[2.0_f64, 1.0]).err(),
        Some(OrderError::Unsorted { index: 1 })
    );
    assert_eq!(
        EmpiricalProbability::new(2, NonZeroU64::MIN),
        Err(OrderError::InvalidProbability)
    );
    let extremes = [-f64::MAX, f64::MAX];
    let sample = SortedSample::new(&extremes).expect("finite");
    assert_eq!(sample.median().to_bits(), 0.0_f64.to_bits());
    assert_eq!(
        sample.empirical_iqr().err(),
        Some(OrderError::Unrepresentable)
    );
    let positive = [f64::MAX; 2];
    assert_eq!(
        SortedSample::new(&positive)
            .expect("finite")
            .median()
            .to_bits(),
        f64::MAX.to_bits()
    );
    let tiny = [f64::from_bits(1); 2];
    assert_eq!(
        SortedSample::new(&tiny).expect("finite").median().to_bits(),
        1
    );
    let zero = [-0.0_f64, 0.0];
    let sample = SortedSample::new(&zero).expect("finite");
    assert_eq!(sample.minimum().to_bits(), (-0.0_f64).to_bits());
    assert_eq!(sample.maximum().to_bits(), 0.0_f64.to_bits());
}

fn mad_fixture<T: RealField>() {
    let values = [-8.0, -2.0, -2.0, 4.0, 9.0, 12.0, 20.0, 100.0].map(T::from_f64);
    let sample = SortedSample::new(&values).expect("sorted");
    let (mad, allocations) = measure(|| sample.median_absolute_deviation().expect("finite"));
    // Sorted absolute deviations: 2.5,2.5,5.5,8.5,8.5,13.5,14.5,93.5.
    assert_eq!(mad, T::from_f64(8.5));
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn median_absolute_deviation_all_four_scalars() {
    mad_fixture::<f32>();
    mad_fixture::<f64>();
    mad_fixture::<F32>();
    mad_fixture::<F64>();
}

#[test]
fn median_absolute_deviation_matches_independent_sort() {
    // Enumerate 5^6 multisets via ordered tuples, with ties and both parities.
    for code in 0_u32..15_625 {
        let mut digits = code;
        let mut values = [0.0_f64; 6];
        for value in &mut values {
            *value = f64::from(digits % 5) - 2.0;
            digits /= 5;
        }
        for n in 1..=6 {
            let mut sorted = values;
            sorted[..n].sort_unstable_by(f64::total_cmp);
            let middle = f64::midpoint(sorted[(n - 1) / 2], sorted[n / 2]);
            let mut deviations = [0.0_f64; 6];
            for (d, x) in deviations.iter_mut().zip(&sorted[..n]) {
                *d = (*x - middle).abs();
            }
            deviations[..n].sort_unstable_by(f64::total_cmp);
            let expected = f64::midpoint(deviations[(n - 1) / 2], deviations[n / 2]);
            let actual = SortedSample::new(&sorted[..n])
                .expect("sorted")
                .median_absolute_deviation()
                .expect("exact dyadic deviations");
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
    }
}

#[test]
fn median_absolute_deviation_ignores_irrelevant_overflowing_tail() {
    for (values, expected) in [
        ([-f64::MAX, f64::MAX, f64::MAX], 0.0),
        ([-f64::MAX, 0.0, f64::MAX], f64::MAX),
        ([f64::MAX; 3], 0.0),
    ] {
        let actual = SortedSample::new(&values)
            .expect("sorted")
            .median_absolute_deviation()
            .expect("representable median deviation");
        assert_eq!(actual.to_bits(), expected.to_bits());
    }
    let values = [-f64::MAX, -f64::MAX, f64::MAX, f64::MAX];
    assert_eq!(
        SortedSample::new(&values)
            .expect("sorted")
            .median_absolute_deviation()
            .expect("finite midpoint")
            .to_bits(),
        f64::MAX.to_bits()
    );
}
