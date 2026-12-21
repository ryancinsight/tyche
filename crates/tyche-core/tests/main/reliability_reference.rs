//! Independent reliability-weighted estimators and failure laws.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{
    CovarianceError, ReliabilityCovariance, ReliabilityError, ReliabilityMoments,
};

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

fn matrix_reference<T: RealField>() {
    // x=(1,4,7), y=(2,5,0), weights=(1,2,3).
    // Weighted mean (5,2), centered sums [[30,-18],[-18,30]].
    // Population divide by 6; corrected divide by 11/3.
    let rows = [([1.0, 2.0], 1.0), ([4.0, 5.0], 2.0), ([7.0, 0.0], 3.0)];
    for scale in [2.0_f64.powi(-20), 1.0, 2.0_f64.powi(20)] {
        let mut full = ReliabilityCovariance::<T, 2>::new();
        let mut left = ReliabilityCovariance::<T, 2>::new();
        let mut right = ReliabilityCovariance::<T, 2>::new();
        let mut scalar = ReliabilityMoments::<T>::new();
        for (i, (row, weight)) in rows.into_iter().enumerate() {
            let row = row.map(T::from_f64);
            let weight = T::from_f64(weight * scale);
            full.update(&row, weight).expect("valid");
            scalar.update(row[0], weight).expect("valid");
            if i == 0 {
                left.update(&row, weight).expect("valid");
            } else {
                right.update(&row, weight).expect("valid");
            }
        }
        left.merge(right).expect("valid");
        for stats in [full, left] {
            assert_eq!(stats.count(), 3);
            let [x, y] = stats.mean().expect("defined");
            near(x, 5.0);
            near(y, 2.0);
            let population = stats.population_covariance().expect("defined");
            let corrected = stats.reliability_covariance().expect("defined");
            for (i, row) in [[5.0, -3.0], [-3.0, 5.0]].iter().enumerate() {
                for (j, &expected) in row.iter().enumerate() {
                    near(population[i][j], expected);
                    near(corrected[i][j], expected * 18.0 / 11.0);
                    assert_eq!(population[i][j], population[j][i]);
                    assert_eq!(corrected[i][j], corrected[j][i]);
                }
            }
            near(stats.effective_sample_size().expect("defined"), 18.0 / 7.0);
        }
        assert_eq!(
            full.population_covariance().expect("defined")[0][0],
            scalar.population_variance().expect("defined")
        );
    }
}

#[test]
fn reliability_matrix_all_four_scalars() {
    matrix_reference::<f32>();
    matrix_reference::<f64>();
    matrix_reference::<F32>();
    matrix_reference::<F64>();
}

#[test]
fn reliability_matrix_dominant_weight_and_transactional_failure() {
    let mut stats = ReliabilityCovariance::<f32, 2>::new();
    stats.update(&[1.0, 5.0], 1.0).expect("valid");
    let before = stats;
    assert_eq!(
        stats.update(&[3.0, f32::NAN], 1.0),
        Err(ReliabilityError::Statistics(
            CovarianceError::NonFiniteObservation { coordinate: 1 }
        ))
    );
    assert_eq!(stats, before);
    let (matrix, allocations) = measure(|| {
        stats.update(&[3.0, 1.0], 16_777_216.0).expect("valid");
        stats.reliability_covariance().expect("defined")
    });
    for (i, row) in [[2.0, -4.0], [-4.0, 8.0]].iter().enumerate() {
        for (j, &expected) in row.iter().enumerate() {
            near(matrix[i][j], expected);
        }
    }
    assert_eq!(allocations, AllocationDelta::default());
    let mut zero_width = ReliabilityCovariance::<f64, 0>::new();
    assert_eq!(
        zero_width.update(&[], 1.0),
        Err(ReliabilityError::Statistics(
            CovarianceError::EmptyDimension
        ))
    );
    assert_eq!(zero_width.count(), 0);
    assert_eq!(
        size_of::<ReliabilityMoments<f64>>(),
        size_of::<ReliabilityCovariance<f64, 1>>()
    );
}

#[test]
fn reliability_merge_failures_leave_state_unchanged() {
    let refused = Err(ReliabilityError::Statistics(
        CovarianceError::Unrepresentable,
    ));
    // The mean step fails at coordinate 1 after coordinate 0 succeeded.
    let mut stats = ReliabilityCovariance::<f64, 2>::new();
    stats.update(&[1.0, 1.7e308], 1.0).expect("valid");
    let before = stats;
    assert_eq!(stats.update(&[2.0, -1.7e308], 1.0), refused);
    assert_eq!(stats, before);
    // Staged centered products overflow while every product is finite.
    let mut stats = ReliabilityCovariance::<f64, 2>::new();
    let mut failed = false;
    for step in 0..200_u32 {
        let sign = if step % 2 == 0 { 1.0 } else { -1.0 };
        let before = stats;
        let result = stats.update(&[sign * 0.6e154, 1.0 + f64::from(step)], 1.0);
        if result.is_err() {
            assert_eq!(result, refused);
            assert_eq!(stats, before);
            failed = true;
            break;
        }
    }
    assert!(failed);
    // A term that rounds to zero is refused term by term.
    let mut stats = ReliabilityCovariance::<f64, 2>::new();
    stats.update(&[0.0, 0.0], 1.0).expect("valid");
    let before = stats;
    assert_eq!(stats.update(&[1e-170, 1.0], 1.0), refused);
    assert_eq!(stats, before);
}
