//! Independent integer and floating-point witnesses for streaming covariance.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{Covariance, CovarianceError, PopulationVariance, SampleVariance};

fn exact_matrix<T: RealField>() {
    // Mean (2,1,7), centered rows (-1,1,0),(1,-1,0),(0,0,0),(0,0,0).
    // The exact cross-product matrix is [[2,-2,0],[-2,2,0],[0,0,0]].
    let rows = [
        [1.0, 2.0, 7.0],
        [3.0, 0.0, 7.0],
        [2.0, 1.0, 7.0],
        [2.0, 1.0, 7.0],
    ];
    let mut covariance = Covariance::<T, 3>::new();
    let mut left = Covariance::<T, 3>::new();
    let mut right = Covariance::<T, 3>::new();
    for (index, row) in rows.into_iter().enumerate() {
        let row = row.map(T::from_f64);
        covariance.update(&row).expect("finite observation");
        if index < 2 {
            left.update(&row).expect("finite observation");
        } else {
            right.update(&row).expect("finite observation");
        }
    }
    left.merge(right).expect("representable merge");
    assert_eq!(covariance, left);
    assert_eq!(
        covariance.mean().expect("nonempty"),
        [2.0, 1.0, 7.0].map(T::from_f64)
    );
    let expected = [[2.0, -2.0, 0.0], [-2.0, 2.0, 0.0], [0.0; 3]];
    let population = covariance
        .covariance::<PopulationVariance>()
        .expect("defined");
    let sample = covariance.covariance::<SampleVariance>().expect("defined");
    for (row, values) in expected.iter().enumerate() {
        for (col, &value) in values.iter().enumerate() {
            assert_eq!(population[row][col], T::from_f64(value / 4.0));
            assert_eq!(sample[row][col], T::from_f64(value) / T::from_f64(3.0));
        }
    }
    assert_eq!(covariance.pearson(0, 1).expect("defined"), -T::ONE);
    assert_eq!(
        covariance.pearson(0, 2).err(),
        Some(CovarianceError::UndefinedCorrelation)
    );
}

#[test]
fn analytic_covariance_matrix_all_four_scalars() {
    exact_matrix::<f32>();
    exact_matrix::<f64>();
    exact_matrix::<F32>();
    exact_matrix::<F64>();
}

#[test]
fn large_offsets_and_partition_merge_preserve_small_spread() {
    let origin = 2.0_f64.powi(40);
    // Two equal-sized partitions with different means. Exact centered sum:
    // [-3,-1,1,3] has squared sum 20; second coordinate = -2 * first.
    let mut left = Covariance::<f64, 2>::new();
    let mut right = Covariance::<f64, 2>::new();
    for offset in [-3.0, -1.0] {
        left.update(&[origin + offset, origin - 2.0 * offset])
            .expect("finite");
    }
    for offset in [1.0, 3.0] {
        right
            .update(&[origin + offset, origin - 2.0 * offset])
            .expect("finite");
    }
    left.merge(right).expect("finite");
    assert_eq!(
        left.mean().expect("defined").map(f64::to_bits),
        [origin.to_bits(); 2]
    );
    let matrix = left.covariance::<PopulationVariance>().expect("defined");
    assert_eq!(
        matrix.map(|row| row.map(f64::to_bits)),
        [[5.0_f64, -10.0], [-10.0, 20.0]].map(|row| row.map(f64::to_bits))
    );
}

#[test]
fn invalid_updates_and_overflow_leave_previous_state_unchanged() {
    let mut covariance = Covariance::<f64, 2>::new();
    assert_eq!(
        covariance.mean().err(),
        Some(CovarianceError::InsufficientSamples(
            tyche_core::InsufficientSamples::new(1, 0)
        ))
    );
    covariance.update(&[1.0, 2.0]).expect("finite");
    assert_eq!(
        covariance.covariance::<SampleVariance>().err(),
        Some(CovarianceError::InsufficientSamples(
            tyche_core::InsufficientSamples::new(2, 1)
        ))
    );
    let before = covariance;
    assert_eq!(
        covariance.update(&[0.0, f64::NAN]),
        Err(CovarianceError::NonFiniteObservation { coordinate: 1 })
    );
    assert_eq!(covariance, before);
    assert_eq!(
        covariance.update(&[1e200, 2.0]),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(covariance, before);
    assert_eq!(
        covariance.pearson(0, 2).err(),
        Some(CovarianceError::IndexOutOfBounds)
    );

    let mut empty = Covariance::<f64, 0>::new();
    assert_eq!(empty.update(&[]), Err(CovarianceError::EmptyDimension));

    let mut constant = Covariance::<f64, 1>::new();
    constant.update(&[0.0]).expect("finite");
    for _ in 0..63 {
        constant.merge(constant).expect("count fits");
    }
    assert_eq!(constant.count(), 1_u64 << 63);
    let before = constant;
    assert_eq!(
        constant.merge(constant),
        Err(CovarianceError::CountOverflow)
    );
    assert_eq!(constant, before);
}

#[test]
fn signed_correlation_preserves_finite_moments_at_extreme_scales() {
    for exponent in [-500, 500] {
        let scale = 2.0_f64.powi(exponent);
        let mut covariance = Covariance::<f64, 2>::new();
        covariance.update(&[-scale, scale]).expect("finite");
        covariance.update(&[scale, -scale]).expect("finite");
        assert_eq!(
            covariance.pearson(0, 1).expect("defined").to_bits(),
            (-1.0_f64).to_bits()
        );
        let expected = scale * scale;
        assert_eq!(
            covariance
                .covariance::<PopulationVariance>()
                .expect("defined")[0][0]
                .to_bits(),
            expected.to_bits()
        );
    }
}

fn exactly_linear_correlation<T: RealField>() {
    // #216: x = [1, 2, 4], y = 3x. The accumulated centered sum of x is one
    // ulp below 14/3 in binary64, so the rounded quotient exceeds 1.
    let mut positive = Covariance::<T, 2>::new();
    let mut negative = Covariance::<T, 2>::new();
    for x in [1.0, 2.0, 4.0] {
        positive
            .update(&[T::from_f64(x), T::from_f64(3.0 * x)])
            .expect("finite");
        negative
            .update(&[T::from_f64(x), T::from_f64(-2.5 * x)])
            .expect("finite");
    }
    let (up, down) = (
        positive.pearson(0, 1).expect("defined"),
        negative.pearson(0, 1).expect("defined"),
    );
    assert!(up <= T::ONE && T::ONE - up <= T::from_f64(2.0) * T::EPSILON);
    assert!(down >= -T::ONE && T::ONE + down <= T::from_f64(2.0) * T::EPSILON);
    if T::EPSILON == T::from_f64(f64::EPSILON) {
        // The reported binary64 case rounds to 1 + ulp before the clamp.
        assert_eq!(up, T::ONE);
    }

    // Pseudo-random exactly linear data: every result is defined and lies in
    // [-1, 1], within the accumulated roundoff of the exact correlation.
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    for trial in 0..200_u32 {
        let slope = if trial % 2 == 0 { 3.0 } else { -2.5 };
        let mut covariance = Covariance::<T, 2>::new();
        for _ in 0..50 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[expect(clippy::cast_precision_loss, reason = "53-bit fraction")]
            let x = T::from_f64((state >> 11) as f64 / (1_u64 << 53) as f64);
            covariance
                .update(&[x, x * T::from_f64(slope)])
                .expect("finite");
        }
        let r = covariance.pearson(0, 1).expect("defined for linear data");
        assert!(r.abs() <= T::ONE);
        assert!((r.abs() - T::ONE).abs() <= T::from_f64(64.0) * T::EPSILON);
        assert_eq!(r < T::ZERO, slope < 0.0);
    }
}

#[test]
fn exactly_linear_data_has_unit_correlation_for_all_four_scalars() {
    exactly_linear_correlation::<f32>();
    exactly_linear_correlation::<f64>();
    exactly_linear_correlation::<F32>();
    exactly_linear_correlation::<F64>();
}

#[test]
fn covariance_streaming_and_finalization_allocate_nothing() {
    let mut covariance = Covariance::<f64, 2>::new();
    let (matrix, allocations) = measure(|| {
        for i in 0..128 {
            let value = f64::from(i);
            covariance.update(&[value, -value]).expect("finite");
        }
        covariance
            .covariance::<PopulationVariance>()
            .expect("defined")
    });
    // Var of integers 0..127 = (128²-1)/12 = 1365.25.
    assert_eq!(matrix[0][0].to_bits(), 1365.25_f64.to_bits());
    assert_eq!(matrix[0][1].to_bits(), (-1365.25_f64).to_bits());
    assert_eq!(allocations, AllocationDelta::default());
}

fn certified_numacc1<T: RealField>() {
    // NIST StRD NumAcc1 (certified mean 10_000_002, sample SD 1):
    // https://www.itl.nist.gov/div898/strd/univ/addinfo/numacc1.html
    // All three input integers are exact in binary32 and binary64.
    // The centered values are -1, 0, 1: sum of squares = 2 exactly.
    // Allow eight epsilons for the two centered rank-one updates and final
    // divisions, not an error proportional to the large common offset.
    let tolerance = T::from_f64(8.0) * T::EPSILON;
    for offsets in [
        [0.0, -1.0, 1.0],
        [0.0, 1.0, -1.0],
        [-1.0, 0.0, 1.0],
        [-1.0, 1.0, 0.0],
        [1.0, 0.0, -1.0],
        [1.0, -1.0, 0.0],
    ] {
        let rows = offsets.map(|offset| [T::from_f64(10_000_002.0 + offset)]);
        let mut sequential = Covariance::<T, 1>::new();
        let mut left = Covariance::<T, 1>::new();
        let mut right = Covariance::<T, 1>::new();
        for (index, row) in rows.iter().enumerate() {
            sequential.update(row).expect("finite");
            if index == 0 {
                left.update(row).expect("finite");
            } else {
                right.update(row).expect("finite");
            }
        }
        left.merge(right).expect("finite");
        for accumulator in [sequential, left] {
            assert_eq!(
                accumulator.mean().expect("defined"),
                [T::from_f64(10_000_002.0)]
            );
            let sample = accumulator.covariance::<SampleVariance>().expect("defined")[0][0];
            let population = accumulator
                .covariance::<PopulationVariance>()
                .expect("defined")[0][0];
            assert!((sample - T::ONE).abs() <= tolerance, "NumAcc1 sample");
            assert!(
                (population - T::from_f64(2.0 / 3.0)).abs() <= tolerance,
                "NumAcc1 population"
            );
        }
    }
}

#[test]
fn nist_numacc1_covariance_is_translation_stable() {
    certified_numacc1::<f32>();
    certified_numacc1::<f64>();
    certified_numacc1::<F32>();
    certified_numacc1::<F64>();
}

fn singleton_and_partition_recurrence<T: RealField>() {
    // The exact centered products for rows (1, 5), (3, 1), (5, -3)
    // are [[8, -16], [-16, 32]], with mean (3, 1).
    let mut sequential = Covariance::<T, 2>::new();
    let mut merged = Covariance::<T, 2>::new();
    for row in [[1.0, 5.0], [3.0, 1.0], [5.0, -3.0]] {
        let row = row.map(T::from_f64);
        sequential.update(&row).expect("finite");
        let mut singleton = Covariance::<T, 2>::new();
        singleton.update(&row).expect("finite");
        merged.merge(singleton).expect("finite");
        assert_eq!(sequential, merged);
    }
    assert_eq!(
        sequential.mean().expect("defined"),
        [T::from_f64(3.0), T::ONE]
    );
    assert_eq!(
        *sequential.centered_products(),
        [[8.0, -16.0], [-16.0, 32.0]].map(|row| row.map(T::from_f64))
    );
}

#[test]
fn singleton_and_partition_share_the_same_rank_one_recurrence() {
    singleton_and_partition_recurrence::<f32>();
    singleton_and_partition_recurrence::<f64>();
    singleton_and_partition_recurrence::<F32>();
    singleton_and_partition_recurrence::<F64>();
}

fn frequency_fixture<T: RealField>() {
    use core::num::NonZeroU64;

    // Three copies of (1, 5), one copy of (5, -3).
    // Mean (2, 3), centered sums [[12,-24],[-24,48]].
    let first = [T::ONE, T::from_f64(5.0)];
    let last = [T::from_f64(5.0), T::from_f64(-3.0)];
    let three = NonZeroU64::new(3).expect("positive frequency");
    let mut compressed = Covariance::<T, 2>::new();
    let ((), allocations) = measure(|| {
        compressed.update_frequency(&first, three).expect("finite");
        compressed
            .update_frequency(&last, NonZeroU64::MIN)
            .expect("finite");
    });
    assert_eq!(allocations, AllocationDelta::default());
    let mut expanded = Covariance::<T, 2>::new();
    for row in [first, first, first, last] {
        expanded.update(&row).expect("finite");
    }
    let mut partition = Covariance::<T, 2>::new();
    partition
        .update_frequency(&last, NonZeroU64::MIN)
        .expect("finite");
    let mut reversed = Covariance::<T, 2>::new();
    reversed.update_frequency(&first, three).expect("finite");
    partition.merge(reversed).expect("finite");
    let mut reversed_order = Covariance::<T, 2>::new();
    reversed_order.update(&last).expect("finite");
    reversed_order
        .update_frequency(&first, three)
        .expect("finite");
    for accumulator in [compressed, expanded, partition, reversed_order] {
        assert_eq!(accumulator.count(), 4);
        assert_eq!(
            accumulator.mean().expect("defined"),
            [2.0, 3.0].map(T::from_f64)
        );
        assert_eq!(
            accumulator
                .covariance::<PopulationVariance>()
                .expect("defined"),
            [[3.0, -6.0], [-6.0, 12.0]].map(|row| row.map(T::from_f64))
        );
        assert_eq!(
            accumulator.covariance::<SampleVariance>().expect("defined"),
            [[4.0, -8.0], [-8.0, 16.0]].map(|row| row.map(T::from_f64))
        );
    }
}

#[test]
fn integer_frequency_weights_match_expanded_observations() {
    frequency_fixture::<f32>();
    frequency_fixture::<f64>();
    frequency_fixture::<F32>();
    frequency_fixture::<F64>();
}

#[test]
fn frequency_count_overflow_and_invalid_input_are_transactional() {
    use core::num::NonZeroU64;

    let mut accumulator = Covariance::<f64, 1>::new();
    let maximum = NonZeroU64::new(u64::MAX).expect("positive frequency");
    assert_eq!(
        accumulator.update_frequency(&[f64::NAN], maximum),
        Err(CovarianceError::NonFiniteObservation { coordinate: 0 })
    );
    assert_eq!(accumulator.count(), 0);
    accumulator
        .update_frequency(&[7.0], maximum)
        .expect("count fits");
    assert_eq!(accumulator.count(), u64::MAX);
    assert_eq!(
        accumulator.covariance::<SampleVariance>().expect("defined")[0][0].to_bits(),
        0.0_f64.to_bits()
    );
    let before = accumulator;
    assert_eq!(
        accumulator.update_frequency(&[7.0], NonZeroU64::MIN),
        Err(CovarianceError::CountOverflow)
    );
    assert_eq!(accumulator, before);
    let mut empty = Covariance::<f64, 0>::new();
    assert_eq!(
        empty.update_frequency(&[], maximum),
        Err(CovarianceError::EmptyDimension)
    );
}

fn cancelled_origin_fixture<T: RealField>() {
    // Independent centered-product oracle:
    // x=(0,0,3), y=(1,-1,3e), mean=(1,e), cross=6e.
    // The old fixed origin evaluates (3e-1)+1 as zero in T.
    let e = T::EPSILON.scale_binary(-8);
    let three = T::from_f64(3.0);
    let six = T::from_f64(6.0);
    let mut prefix = Covariance::<T, 2>::new();
    prefix.update(&[T::ZERO, T::ONE]).expect("finite");
    prefix.update(&[T::ZERO, -T::ONE]).expect("finite");
    let last = [three, three * e];
    let mut sequential = prefix;
    let ((), allocations) = measure(|| sequential.update(&last).expect("finite"));
    assert_eq!(allocations, AllocationDelta::default());
    let mut singleton = Covariance::<T, 2>::new();
    singleton.update(&last).expect("finite");
    prefix.merge(singleton).expect("finite");
    for result in [sequential, prefix] {
        assert_eq!(
            result.centered_products()[0][1],
            six * e,
            "cancelled origin cross product"
        );
        assert_eq!(result.mean().expect("nonempty"), [T::ONE, e]);
    }

    // Nonzero cancellation: first two responses have exact mean 1/4.
    // The last response is the next representable value above that mean.
    // Its exact centered cross product is twice the perturbation.
    let quarter = T::from_f64(0.25);
    let step = T::EPSILON.scale_binary(-2);
    let mut partial = Covariance::<T, 2>::new();
    for row in [
        [T::ZERO, T::ONE],
        [T::ZERO, -T::from_f64(0.5)],
        [three, quarter + step],
    ] {
        partial.update(&row).expect("finite");
    }
    assert_eq!(
        partial.centered_products()[0][1],
        step + step,
        "partially cancelled origin cross product"
    );
}

#[test]
fn cancelled_origin_preserves_small_cross_products() {
    cancelled_origin_fixture::<f32>();
    cancelled_origin_fixture::<f64>();
    cancelled_origin_fixture::<F32>();
    cancelled_origin_fixture::<F64>();
}
