//! Independent enumerated `BCa` references.

use core::num::NonZeroU64;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::ShapeError;
use tyche_core::uncertainty::{BootstrapIntervalError, BootstrapIntervalPolicy};

fn policy() -> BootstrapIntervalPolicy {
    BootstrapIntervalPolicy::new(1, NonZeroU64::new(40).expect("positive")).expect("valid")
}

// Exhaust 4^4 ordered resamples of [1,2,4,8]. Independent SciPy 1.17
// ndtri/ndtr reference: below=124, equal=24, above=108. Jackknife means
// 14/3, 13/3, 11/3, 7/3. Type-1 ranks 14 and 254. Every replicate mean is
// dyadic, so all four scalar types hold the same values exactly.
fn enumerated<T: RealField>() {
    let data = [1.0_f64, 2.0, 4.0, 8.0];
    let mut reps = [T::ZERO; 256];
    for (index, value) in reps.iter_mut().enumerate() {
        *value = T::from_f64(
            (data[index / 64] + data[index / 16 % 4] + data[index / 4 % 4] + data[index % 4])
                * 0.25,
        );
    }
    reps.sort_unstable_by(|a, b| a.partial_cmp(b).expect("finite"));
    let jackknife = [14.0 / 3.0, 13.0 / 3.0, 11.0 / 3.0, 7.0 / 3.0].map(T::from_f64);
    let (result, allocations) = measure(|| {
        policy()
            .bca(T::from_f64(3.75), &reps, &jackknife)
            .expect("defined")
    });
    assert_eq!(allocations, AllocationDelta::default());
    // binary32 jackknife values carry their own rounding into the skewness.
    let tolerance = if T::EPSILON.to_f64() > 1e-10 {
        1e-6
    } else {
        128.0 * f64::EPSILON
    };
    let [lower, upper] = result.adjusted_probabilities();
    for (actual, expected) in [
        (result.bias_correction(), 0.078_412_412_733_112_2),
        (result.acceleration(), 0.054_733_977_874_974_894),
        (lower, 0.051_819_696_917_298_95),
        (upper, 0.991_172_284_929_054_8),
    ] {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} {expected}"
        );
    }
    assert_eq!(result.interval().lower(), T::from_f64(1.75));
    assert_eq!(result.interval().upper(), T::from_f64(7.0));
}

#[test]
fn enumerated_bca_matches_independent_normal_adjustments() {
    enumerated::<f64>();
    enumerated::<F64>();
    enumerated::<f32>();
    enumerated::<F32>();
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
    assert_eq!(result.bias_correction().to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.acceleration().abs().to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.interval().lower().to_bits(), 0.0_f64.to_bits());
    assert_eq!(result.interval().upper().to_bits(), 8.0_f64.to_bits());
    assert_eq!(
        result.interval(),
        policy.percentile(&reps).expect("defined")
    );
}

#[test]
fn exhaustive_bernoulli_bca_coverage_and_refusals() {
    // Enumerate all 16 ordered original samples and 256 ordered resamples
    // per sample. Independent binomial counts and normal adjustment give
    // endpoint pairs [0, 1/2], [1/4, 3/4], [1/2, 1] for k=1,2,3.
    // Constant original samples must be refused, not counted as intervals.
    let policy =
        BootstrapIntervalPolicy::new(1, NonZeroU64::new(8).expect("positive")).expect("valid");
    let mut covered = [0_u32; 2];
    let mut refused = [0_u32; 2];
    let mut missed = [0_u32; 2];
    let weights = [81, 27, 9, 3, 1];
    let endpoints: [[f64; 2]; 3] = [[0.0, 0.5], [0.25, 0.75], [0.5, 1.0]];
    for mask in 0_usize..16 {
        let k = usize::try_from(mask.count_ones()).expect("four bits");
        let data: [f64; 4] = core::array::from_fn(|i| if mask & (1 << i) == 0 { 0.0 } else { 1.0 });
        let sum = data.iter().sum::<f64>();
        let jackknife: [f64; 4] = core::array::from_fn(|i| (sum - data[i]) / 3.0);
        let mut reps: [f64; 256] = core::array::from_fn(|i| {
            (data[i / 64] + data[i / 16 % 4] + data[i / 4 % 4] + data[i % 4]) * 0.25
        });
        reps.sort_unstable_by(f64::total_cmp);
        let (result, allocations) = measure(|| policy.bca(sum * 0.25, &reps, &jackknife));
        assert_eq!(allocations, AllocationDelta::default());
        let sample_weights = [weights[k], 1];
        if k == 0 || k == 4 {
            assert_eq!(
                result,
                Err(BootstrapIntervalError::Jackknife(ShapeError::Constant))
            );
            for (total, weight) in refused.iter_mut().zip(sample_weights) {
                *total += weight;
            }
            continue;
        }
        let interval = result.expect("nonconstant sample").interval();
        let expected = endpoints[k - 1];
        assert_eq!(interval.lower().to_bits(), expected[0].to_bits());
        assert_eq!(interval.upper().to_bits(), expected[1].to_bits());
        for (i, probability) in [0.25, 0.5].into_iter().enumerate() {
            if interval.lower() <= probability && probability <= interval.upper() {
                covered[i] += sample_weights[i];
            } else {
                missed[i] += sample_weights[i];
            }
        }
    }
    // For p=1/4, ordered sample weights are 3^(4-k) / 256.
    // For p=1/2, each ordered sample has probability 1/16.
    assert_eq!(covered, [162, 14]);
    assert_eq!(refused, [82, 2]);
    assert_eq!(missed, [12, 0]);
}

// One outlying jackknife value gives skewness about sqrt(n), so the
// acceleration nears -1/6; with the estimate at the bottom of 100 000
// replicates z0 is about -4.1, and 1 - a (z0 + z) crosses zero for the
// lower tail. The pole must be refused, not clipped.
#[test]
fn bca_refuses_an_adjustment_that_crosses_the_pole() {
    let reps: Vec<f64> = (0..100_000).map(f64::from).collect();
    let mut jackknife = vec![0.0_f64; 1000];
    jackknife[0] = 1000.0;
    let result = policy().bca(1.5, &reps, &jackknife);
    assert_eq!(result, Err(BootstrapIntervalError::SingularAdjustment));
    // Without the outlier's skew the same bias is a defined interval.
    jackknife[0] = 0.0;
    jackknife[1] = 1.0;
    jackknife[2] = -1.0;
    assert!(policy().bca(1.5, &reps, &jackknife).is_ok());
}
