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
