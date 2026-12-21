//! Independently enumerated bootstrap interval witnesses.

use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::OrderError;
use tyche_core::uncertainty::{BootstrapIntervalError, BootstrapIntervalPolicy};

fn quarter() -> BootstrapIntervalPolicy {
    BootstrapIntervalPolicy::new(1, NonZeroU64::new(4).expect("positive")).expect("valid tail")
}

fn enumerated<T: RealField>() {
    // Exhaust all four ordered samples of size two from {0, 2}.
    // Means: 0, 1, 1, 2; exact type-1 ranks 1 and 3 at p=1/4,3/4.
    let population = [0.0, 2.0];
    let mut means = [0.0; 4];
    for (i, a) in population.into_iter().enumerate() {
        for (j, b) in population.into_iter().enumerate() {
            means[2 * i + j] = f64::midpoint(a, b);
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

// With u = spacing immediately above one, the exact reflection is
// 2*(1-3u) - (-2-4u) = 4-2u, the predecessor of four.
// The former nested subtraction rounds the intermediate sum, returning 4-4u.
fn reflection_rounding<T: RealField>(u: f64) {
    let estimate = T::from_f64(1.0 - 3.0 * u);
    let quantile = T::from_f64(-2.0 - 4.0 * u);
    let expected = T::from_f64(4.0 - 2.0 * u);
    let (interval, allocations) = measure(|| {
        quarter()
            .basic(estimate, &[quantile; 4])
            .expect("finite exact reflection")
    });
    assert_eq!(interval.lower(), expected);
    assert_eq!(interval.upper(), expected);
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn basic_interval_avoids_intermediate_rounding() {
    reflection_rounding::<f32>(f64::from(f32::EPSILON));
    reflection_rounding::<F32>(f64::from(f32::EPSILON));
    reflection_rounding::<f64>(f64::EPSILON);
    reflection_rounding::<F64>(f64::EPSILON);
}

#[test]
fn paired_bootstrap_replays_independent_replicate_ranges() {
    use core::convert::Infallible;
    use tyche_core::{Bootstrap, Seed, SplitMix64};

    // Integer Mix13/multiply-high oracle for seed 17, population four,
    // three draws: (0,2,2), (1,1,3), (3,3,0).
    let data = [(1.0_f64, 10.0_f64), (2.0, 20.0), (3.0, 30.0), (4.0, 40.0)];
    let design = Bootstrap::<SplitMix64>::new(4, 3).expect("valid");
    let statistic = |rows: &[(f64, f64)], indices: &[usize]| -> Result<f64, Infallible> {
        let mut sum = 0.0;
        for &i in indices {
            let (x, y) = rows[i];
            assert_eq!(y.to_bits(), (10.0 * x).to_bits());
            sum += x + y;
        }
        Ok(sum)
    };
    let mut output = [0.0; 3];
    let mut scratch = [0; 3];
    let ((), allocations) = measure(|| {
        design
            .evaluate_into(
                Seed::new(17),
                0,
                &data,
                &mut scratch,
                &mut output,
                statistic,
            )
            .expect("valid");
    });
    assert_eq!(allocations, AllocationDelta::default());
    assert_eq!(
        output.map(f64::to_bits),
        [77.0_f64, 88.0, 99.0].map(f64::to_bits)
    );
    let mut partitioned = [0.0; 3];
    design
        .evaluate_into(
            Seed::new(17),
            1,
            &data,
            &mut scratch,
            &mut partitioned[1..],
            statistic,
        )
        .expect("valid");
    design
        .evaluate_into(
            Seed::new(17),
            0,
            &data,
            &mut scratch,
            &mut partitioned[..1],
            statistic,
        )
        .expect("valid");
    assert_eq!(partitioned.map(f64::to_bits), output.map(f64::to_bits));
}

#[test]
fn bootstrap_evaluation_preflight_and_prefix_failure() {
    use tyche_core::{Bootstrap, BootstrapEvaluationError, Seed, SplitMix64};

    let design = Bootstrap::<SplitMix64>::new(2, 2).expect("valid");
    let mut scratch = [usize::MAX; 2];
    let mut output = [-1.0_f64; 3];
    let mut calls = 0;
    let result = design.evaluate_into(
        Seed::new(42),
        u64::MAX,
        &[1, 2],
        &mut scratch,
        &mut output,
        |_, _| {
            calls += 1;
            Ok::<f64, ()>(1.0)
        },
    );
    assert_eq!(result, Err(BootstrapEvaluationError::ReplicateOverflow));
    assert_eq!(calls, 0);
    assert_eq!(scratch, [usize::MAX; 2]);
    assert_eq!(output.map(f64::to_bits), [-1.0_f64; 3].map(f64::to_bits));

    let result = design.evaluate_into(
        Seed::new(42),
        10,
        &[1, 2],
        &mut scratch,
        &mut output,
        |_, _| {
            calls += 1;
            if calls == 2 {
                Ok::<f64, ()>(f64::NAN)
            } else {
                Ok(3.0)
            }
        },
    );
    assert_eq!(
        result,
        Err(BootstrapEvaluationError::NonFinite { replicate: 11 })
    );
    assert_eq!(calls, 2);
    assert_eq!(
        output.map(f64::to_bits),
        [3.0_f64, -1.0, -1.0].map(f64::to_bits)
    );
}

// Enumerate the full sampling law of n=2 Bernoulli observations using four
// equiprobable latent outcomes per observation. The complete conditional
// bootstrap has four ordered resamples; no simulation or tolerance is used.
fn discrete_coverage<T: RealField>() {
    for (successes, expected) in [(1, (6, 0)), (3, (0, 6))] {
        let truth = T::from_f64(if successes == 1 { 0.25 } else { 0.75 });
        let mut percentile_hits = 0;
        let mut basic_hits = 0;
        for i in 0..4 {
            for j in 0..4 {
                let observations = [
                    if i < successes { T::ONE } else { T::ZERO },
                    if j < successes { T::ONE } else { T::ZERO },
                ];
                let mean = (observations[0] + observations[1]) / T::from_f64(2.0);
                let (lo, hi) = if observations[0] <= observations[1] {
                    (observations[0], observations[1])
                } else {
                    (observations[1], observations[0])
                };
                let replicates = [lo, mean, mean, hi];
                let percentile = quarter().percentile(&replicates).expect("finite");
                let basic = quarter().basic(mean, &replicates).expect("finite");
                percentile_hits +=
                    i32::from(percentile.lower() <= truth && truth <= percentile.upper());
                basic_hits += i32::from(basic.lower() <= truth && truth <= basic.upper());
            }
        }
        assert_eq!((percentile_hits, basic_hits), expected);
    }
}

#[test]
fn exact_discrete_bootstrap_coverage_is_not_nominal() {
    discrete_coverage::<f32>();
    discrete_coverage::<f64>();
    discrete_coverage::<F32>();
    discrete_coverage::<F64>();
}

#[test]
fn bootstrap_evaluation_includes_last_counter_address() {
    use core::convert::Infallible;
    use tyche_core::{Bootstrap, Seed, SplitMix64};

    let design = Bootstrap::<SplitMix64>::new(2, 2).expect("valid");
    let seed = Seed::new(17);
    let observations = [1.0_f64, 4.0];
    let statistic = |rows: &[f64], indices: &[usize]| -> Result<f64, Infallible> {
        Ok(rows[indices[0]] + rows[indices[1]])
    };
    let mut scratch = [0; 2];
    let mut output = [-1.0; 2];
    design
        .evaluate_into(
            seed,
            u64::MAX - 1,
            &observations,
            &mut scratch,
            &mut output,
            statistic,
        )
        .expect("inclusive upper address");
    let mut singleton = [-1.0];
    design
        .evaluate_into(
            seed,
            u64::MAX,
            &observations,
            &mut scratch,
            &mut singleton,
            statistic,
        )
        .expect("last address");
    assert_eq!(output[1].to_bits(), singleton[0].to_bits());
    for (replicate, actual) in [(u64::MAX - 1, output[0]), (u64::MAX, output[1])] {
        design
            .fill_into(seed, replicate, &mut scratch)
            .expect("valid");
        assert_eq!(
            actual.to_bits(),
            statistic(&observations, &scratch)
                .expect("finite")
                .to_bits()
        );
    }
}

// External outer-sample fixture: Python random.Random(20261207), 64 calls
// to getrandbits(64), decoded from low to high in four-bit groups. No Tyche
// generator is used for the outer samples. Each group is four Bernoulli(1/2)
// observations, not one categorical observation.
const COVERAGE_WORDS: [u64; 64] = [
    0x27ae_6b1f_f4bd_b52a,
    0x1a23_b247_c9cf_23f5,
    0xb37b_c348_ee6e_708c,
    0x2491_9a8d_2502_f9ca,
    0x5429_6609_a57d_26a5,
    0x4ca5_64d7_4f81_1c2c,
    0x065e_28e2_1576_139a,
    0x9b73_9684_14d2_647f,
    0xceb1_1b90_97af_9811,
    0xf9b4_24d4_51a1_60e0,
    0xfd6a_c13e_a439_7a6a,
    0x897b_5a9b_25c7_4c20,
    0xe057_829c_8969_2083,
    0x3a04_1f1f_a2ac_d453,
    0xaa79_56c8_02ea_a72f,
    0x67a0_279b_3337_5bc2,
    0x204b_bf24_6fa1_a19c,
    0x343c_5f9c_35d1_bf4b,
    0x6088_819c_3d10_c058,
    0x9815_a65a_dd46_74b9,
    0x9ce5_a178_a44e_b618,
    0x7991_0cd7_cd3a_315f,
    0xfbad_5b25_a5e8_9027,
    0x43f6_bc7b_7cd0_064c,
    0x20b5_bf1d_66b2_f43c,
    0xd10a_688d_fc94_5a70,
    0xcc2b_b516_a34e_49c0,
    0xf9b2_f089_b8f8_d5e1,
    0x9f2e_3ed4_478e_f375,
    0xa60e_07d4_4a81_99f2,
    0xa784_0a65_4073_2ecf,
    0xa83a_c778_0ddc_7528,
    0xa252_ff80_d5c9_a593,
    0xee41_2154_1818_e847,
    0x9e91_78d2_cb6b_b088,
    0x1b8b_f967_f3aa_a15c,
    0x2b4d_6d7e_92ec_259c,
    0x0746_7bcc_19d9_d27f,
    0x5c8d_e2b4_3848_e7e8,
    0xaa30_b1df_1f48_1b3e,
    0xb496_0339_83d0_2e42,
    0xddb0_6ce1_0300_eb40,
    0x60e0_9f0a_bd74_47dd,
    0xd839_1032_ac4d_2b15,
    0xf16e_ae78_d06d_540d,
    0x6465_4f40_a353_d1c1,
    0x102a_e1b9_a807_116a,
    0xdced_7f61_2943_612e,
    0xdd7d_caad_151d_c8b2,
    0xd917_ac9e_c26a_48be,
    0x830b_3f0b_d1bf_002b,
    0xaa4b_bd2e_b393_4778,
    0x7f9f_48f4_c8fd_64ce,
    0xa5dd_98a3_aaf5_78c2,
    0x2e14_5139_a658_5a7d,
    0x5217_cd7d_00ab_9381,
    0x52bb_82da_7ddd_036b,
    0xdc51_d9d8_61de_3e40,
    0x9fd5_1321_d420_6b01,
    0x16c5_6af6_2635_65e7,
    0xdae9_6f2d_ed50_0b78,
    0x94c7_8544_0eb0_fa4b,
    0x95b6_05b6_4183_557e,
    0xddb8_f524_8dd5_b6a6,
];

#[test]
fn seeded_finite_bootstrap_coverage_matches_binomial_reference() {
    use core::convert::Infallible;
    use tyche_core::{Bootstrap, Seed, SplitMix64};

    // n=4, B=64, nominal 50% (ranks 16,48). Conditional on k successes,
    // the resampled count X is Binomial(4,k/4). For a target t in count
    // units, coverage = 1 - BinomCDF(15,64,P(X<=t))
    // - BinomSF(47,64,P(X<t)); the two failures are disjoint.
    // Mix over k~Binomial(4,1/2), using t=2 (percentile) or 2*k-2
    // (basic): independent probabilities 0.6626059856740729 and
    // 0.8111883975102349. Central 99.9% binomial bands for 1024 studies:
    // [628,728] and [788,871]. These are model-based bands, not proof of
    // RNG independence or a claim of nominal coverage.
    let design = Bootstrap::<SplitMix64>::new(4, 4).expect("valid");
    let seed = Seed::new(0x2026_1207);
    let ((hits, strata), allocations) = measure(|| {
        let mut first = 0;
        let mut hits = [0_u32; 2];
        let mut strata = [0_u32; 5];
        let mut scratch = [0; 4];
        let mut replicates = [0.0_f64; 64];
        for word in COVERAGE_WORDS {
            for group in 0..16 {
                let nibble = (word >> (4 * group)) & 15;
                let k = nibble.count_ones();
                strata[usize::try_from(k).expect("four bits")] += 1;
                let observations: [f64; 4] =
                    core::array::from_fn(|i| if nibble & (1 << i) == 0 { 0.0 } else { 1.0 });
                let estimate = f64::from(k) * 0.25;
                design
                    .evaluate_into(
                        seed,
                        first,
                        &observations,
                        &mut scratch,
                        &mut replicates,
                        |rows, indices| {
                            Ok::<f64, Infallible>(
                                indices.iter().map(|&i| rows[i]).sum::<f64>() * 0.25,
                            )
                        },
                    )
                    .expect("valid");
                first += 64;
                replicates.sort_unstable_by(f64::total_cmp);
                let percentile = quarter().percentile(&replicates).expect("finite");
                let basic = quarter().basic(estimate, &replicates).expect("finite");
                for (count, interval) in hits.iter_mut().zip([percentile, basic]) {
                    *count += u32::from(interval.lower() <= 0.5 && 0.5 <= interval.upper());
                }
            }
        }
        (hits, strata)
    });
    assert_eq!(allocations, AllocationDelta::default());
    assert_eq!(strata, [66, 273, 373, 259, 53]);
    assert!((628..=728).contains(&hits[0]));
    assert!((788..=871).contains(&hits[1]));
    // Independent Python integer Mix13/multiply-high replay and exact quarter
    // ranks give these hit counts at the specified stream version and seed.
    assert_eq!(hits, [681, 840]);
    println!(
        "seeded coverage: percentile={}, basic={}, n=1024",
        hits[0], hits[1]
    );
}

fn iid_mean_error_reference<T: RealField>() {
    use tyche_core::{CheckedMoments, CovarianceError, SampleVariance};

    // Independent centered-square oracle: [0,0,0,4], mean 1, M2=12,
    // sample variance 4, standard deviation 2, mean standard error 1.
    let mut moments = CheckedMoments::<T>::new();
    assert!(matches!(
        moments.iid_mean_standard_error(),
        Err(CovarianceError::InsufficientSamples(_))
    ));
    moments.update(T::ZERO).expect("finite");
    assert!(matches!(
        moments.iid_mean_standard_error(),
        Err(CovarianceError::InsufficientSamples(_))
    ));
    moments
        .update_frequency(T::ZERO, NonZeroU64::new(2).expect("positive"))
        .expect("frequency");
    assert_eq!(
        moments.iid_mean_standard_error().expect("constant"),
        T::ZERO
    );
    moments.update(T::from_f64(4.0)).expect("finite");
    assert_eq!(moments.centered_sum(), T::from_f64(12.0));
    assert_eq!(
        moments
            .standard_deviation::<SampleVariance>()
            .expect("finite"),
        T::from_f64(2.0)
    );
    let (error, allocations) = measure(|| moments.iid_mean_standard_error().expect("finite"));
    assert_eq!(error, T::ONE);
    assert_eq!(allocations, AllocationDelta::default());

    let mut left = CheckedMoments::<T>::new();
    left.update_frequency(T::ZERO, NonZeroU64::new(3).expect("positive"))
        .expect("frequency");
    let mut right = CheckedMoments::<T>::new();
    right.update(T::from_f64(4.0)).expect("finite");
    left.merge(right).expect("merge");
    assert_eq!(left.iid_mean_standard_error().expect("finite"), T::ONE);
}

#[test]
fn iid_mean_standard_error_matches_analytic_reference() {
    iid_mean_error_reference::<f32>();
    iid_mean_error_reference::<f64>();
    iid_mean_error_reference::<F32>();
    iid_mean_error_reference::<F64>();
}

// When `2 * estimate` overflows, the reflected endpoint must still be the
// correctly rounded `2 * estimate - quantile`. Oracle: scale both inputs by
// 1/4 (exact for these normal magnitudes), reflect there with an exact
// doubling and one rounded subtraction, and scale back exactly.
#[test]
fn basic_interval_overflow_path_is_correctly_rounded() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };
    let mut checked = 0;
    for _ in 0..4096 {
        // Estimates just above 2^1023 leave room for a finite reflection of
        // quantiles far below them, where `estimate - quantile` is inexact.
        let shift = 12 + next() % 41;
        let estimate = f64::from_bits(0x7fe0_0000_0000_0000 | (next() >> shift));
        let exponent = 0x7c0 + next() % 0x3f;
        let quantile = f64::from_bits((exponent << 52) | (next() >> 12));
        assert!(!(estimate + estimate).is_finite());
        let expected = (0.25 * estimate + 0.25 * estimate - 0.25 * quantile) * 4.0;
        let result = quarter().basic(estimate, &[quantile; 4]);
        // The mirrored inputs reflect to the mirrored endpoint, bit for bit.
        assert_eq!(
            quarter()
                .basic(-estimate, &[-quantile; 4])
                .map(|interval| interval.lower().to_bits()),
            result.map(|interval| (-interval.lower()).to_bits())
        );
        // An opposite-sign or subnormal quantile only moves 2t further out.
        assert_eq!(
            quarter().basic(estimate, &[-quantile; 4]),
            Err(BootstrapIntervalError::Unrepresentable)
        );
        assert_eq!(
            quarter().basic(
                estimate,
                &[f64::from_bits(next() & 0x000f_ffff_ffff_ffff); 4]
            ),
            Err(BootstrapIntervalError::Unrepresentable)
        );
        if expected.is_finite() {
            let interval = result.expect("finite reflection");
            assert_eq!(
                interval.lower().to_bits(),
                expected.to_bits(),
                "{estimate:e} {quantile:e}"
            );
            assert_eq!(interval.upper().to_bits(), expected.to_bits());
            checked += 1;
        } else {
            assert_eq!(result, Err(BootstrapIntervalError::Unrepresentable));
        }
    }
    assert!(checked > 500, "{checked}");
}

// More observations than fit (n - 1) * n in u64: the product is formed in
// u128, so the standard error stays finite and matches sd / sqrt(n).
#[test]
fn iid_mean_standard_error_handles_counts_past_u64_products() {
    use tyche_core::{CheckedMoments, SampleVariance};
    let mut moments = CheckedMoments::<f64>::new();
    moments
        .update_frequency(0.0, NonZeroU64::new(1 << 40).expect("positive"))
        .expect("frequency");
    moments.update(1.0).expect("finite");
    let count = moments.count();
    let error = moments.iid_mean_standard_error().expect("finite");
    #[allow(clippy::cast_precision_loss)]
    let reference = moments
        .standard_deviation::<SampleVariance>()
        .expect("finite")
        / (count as f64).sqrt();
    assert!((error - reference).abs() <= 4.0 * f64::EPSILON * reference);
    assert!(error > 0.0);
}

#[test]
fn moving_block_bootstrap_preserves_contiguous_rows() {
    use tyche_core::sampling::MovingBlockBootstrap;
    use tyche_core::{Seed, SplitMix64};

    // Independent integer Mix13 starts (0,2,2), (1,1,3), (3,3,0).
    let expected = [[0, 1, 2, 3, 2, 3], [1, 2, 1, 2, 3, 4], [3, 4, 3, 4, 0, 1]];
    let ((), allocations) = measure(|| {
        let design = MovingBlockBootstrap::<SplitMix64>::new(5, 2, 3).expect("valid");
        assert_eq!(design.population_size(), 5);
        assert_eq!(design.block_length(), 2);
        assert_eq!(design.block_count(), 3);
        assert_eq!(design.resample_size(), 6);
        let mut output = [usize::MAX; 6];
        for (replicate, row) in [(2, expected[2]), (0, expected[0]), (1, expected[1])] {
            design
                .fill_into(Seed::new(17), replicate, &mut output)
                .expect("valid");
            assert_eq!(output, row);
        }
    });
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn moving_block_bootstrap_boundary_and_shape_contracts() {
    use tyche_core::sampling::{MovingBlockBootstrap, MovingBlockError};
    use tyche_core::{Bootstrap, BootstrapError, Seed, SplitMix64};

    type Blocks = MovingBlockBootstrap<SplitMix64>;
    assert_eq!(
        Blocks::new(2, 3, 1),
        Err(MovingBlockError::InvalidBlockLength {
            population_size: 2,
            block_length: 3,
        })
    );
    assert!(Blocks::new(2, 0, 1).is_err());
    assert!(Blocks::new(0, 1, 1).is_err());
    assert_eq!(
        Blocks::new(2, 1, 0),
        Err(MovingBlockError::Design(BootstrapError::EmptyResample))
    );
    assert_eq!(
        Blocks::new(2, 2, usize::MAX),
        Err(MovingBlockError::OutputSizeOverflow)
    );

    let seed = Seed::new(17);
    let full = Blocks::new(3, 3, 2).expect("valid");
    let mut output = [usize::MAX; 6];
    full.fill_into(seed, u64::MAX, &mut output).expect("valid");
    assert_eq!(output, [0, 1, 2, 0, 1, 2]);
    let mut wrong = [usize::MAX; 5];
    assert!(full.fill_into(seed, 0, &mut wrong).is_err());
    assert_eq!(wrong, [usize::MAX; 5]);

    let iid = Bootstrap::<SplitMix64>::new(5, 6).expect("valid");
    let blocks = Blocks::new(5, 1, 6).expect("valid");
    let mut reference = [usize::MAX; 6];
    for replicate in [0, 17, u64::MAX] {
        iid.fill_into(seed, replicate, &mut reference)
            .expect("valid");
        blocks
            .fill_into(seed, replicate, &mut output)
            .expect("valid");
        assert_eq!(output, reference);
    }
}

// Binary32 overflow path: for these exponents `2t - Q` is exact in binary64,
// so one `as f32` is the correctly rounded oracle.
#[allow(clippy::cast_possible_truncation)] // deliberate low-word picks
fn overflow_reflection_binary32<T: RealField>() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut checked = 0;
    for _ in 0..4096 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let shift = 9 + (state >> 59) % 20;
        let estimate = f32::from_bits(0x7f00_0000 | ((state as u32) >> shift));
        let exponent = 0xe0 + u32::try_from((state >> 40) % 0x1f).expect("small");
        let quantile = f32::from_bits((exponent << 23) | ((state >> 8) as u32 & 0x007f_ffff));
        let exact = 2.0 * f64::from(estimate) - f64::from(quantile);
        let expected = exact as f32;
        let result = quarter().basic(T::from_f32(estimate), &[T::from_f32(quantile); 4]);
        if expected.is_finite() {
            let interval = result.expect("finite reflection");
            assert_eq!(
                interval.lower(),
                T::from_f32(expected),
                "{estimate:e} {quantile:e}"
            );
            checked += 1;
        } else {
            assert_eq!(result, Err(BootstrapIntervalError::Unrepresentable));
        }
    }
    assert!(checked > 500, "{checked}");
}

#[test]
fn basic_interval_overflow_path_is_correctly_rounded_in_binary32() {
    overflow_reflection_binary32::<f32>();
    overflow_reflection_binary32::<F32>();
}

// Binary32 cannot hold (n - 1) * n near the largest count; the exact
// power-of-two rescaling keeps the representable result.
fn iid_error_at_largest_count<T: RealField>() {
    use tyche_core::CheckedMoments;
    for zeros in [u64::MAX - 1, u64::MAX - (1 << 38)] {
        let mut moments = CheckedMoments::<T>::new();
        moments
            .update_frequency(T::ZERO, NonZeroU64::new(zeros).expect("positive"))
            .expect("frequency");
        moments.update(T::ONE).expect("finite");
        let error = moments.iid_mean_standard_error().expect("representable");
        #[allow(clippy::cast_precision_loss)]
        let n = moments.count() as f64;
        let reference = (moments.centered_sum().to_f64() / (n * (n - 1.0))).sqrt();
        let relative = (error.to_f64() - reference).abs() / reference;
        assert!(relative <= 4.0 * f64::from(f32::EPSILON), "{reference:e}");
    }
}

#[test]
fn iid_mean_standard_error_in_binary32_at_the_largest_count() {
    iid_error_at_largest_count::<f32>();
    iid_error_at_largest_count::<F32>();
}

#[test]
fn stratified_bootstrap_preserves_counts_and_global_draws() {
    use core::num::NonZeroUsize;
    use tyche_core::sampling::StratifiedBootstrap;
    use tyche_core::{Seed, SplitMix64};

    let sizes = [2, 3, 1].map(|n| NonZeroUsize::new(n).expect("positive"));
    let ((), allocations) = measure(|| {
        let design = StratifiedBootstrap::<SplitMix64>::new(&sizes).expect("valid");
        assert_eq!(design.population_size(), 6);
        assert_eq!(design.stratum_sizes(), &sizes);
        let mut output = [usize::MAX; 6];
        // Independent integer Mix13 and multiply-high oracle, using global
        // draw ordinals 0..6 and stratum-local bounds.
        for (replicate, expected) in [
            (2, [1, 1, 2, 4, 4, 5]),
            (0, [0, 1, 3, 2, 2, 5]),
            (1, [0, 0, 4, 4, 2, 5]),
            (u64::MAX, [0, 0, 4, 3, 2, 5]),
        ] {
            design
                .fill_into(Seed::new(17), replicate, &mut output)
                .expect("valid");
            assert_eq!(output, expected);
            assert!(output[..2].iter().all(|&i| i < 2));
            assert!(output[2..5].iter().all(|&i| (2..5).contains(&i)));
            assert_eq!(output[5], 5);
        }
    });
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn stratified_bootstrap_preflight_and_single_stratum_replay() {
    use core::num::NonZeroUsize;
    use tyche_core::sampling::{StratifiedBootstrap, StratifiedError};
    use tyche_core::{Bootstrap, Seed, SplitMix64};

    type Stratified<'a> = StratifiedBootstrap<'a, SplitMix64>;
    assert_eq!(Stratified::new(&[]), Err(StratifiedError::EmptyStrata));
    let overflow = [NonZeroUsize::MAX, NonZeroUsize::MIN];
    assert_eq!(
        Stratified::new(&overflow),
        Err(StratifiedError::SizeOverflow)
    );

    let sizes = [NonZeroUsize::new(6).expect("positive")];
    let design = Stratified::new(&sizes).expect("valid");
    let mut wrong = [usize::MAX; 5];
    assert_eq!(
        design.fill_into(Seed::new(17), 0, &mut wrong),
        Err(StratifiedError::OutputLength {
            expected: 6,
            actual: 5,
        })
    );
    assert_eq!(wrong, [usize::MAX; 5]);
    let iid = Bootstrap::<SplitMix64>::new(6, 6).expect("valid");
    let mut expected = [0; 6];
    let mut output = [0; 6];
    for replicate in [0, 17, u64::MAX] {
        iid.fill_into(Seed::new(17), replicate, &mut expected)
            .expect("valid");
        design
            .fill_into(Seed::new(17), replicate, &mut output)
            .expect("valid");
        assert_eq!(output, expected);
    }
}
