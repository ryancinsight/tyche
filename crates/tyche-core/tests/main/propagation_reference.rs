//! First-order propagation against independent integer contractions.

#![expect(
    clippy::float_cmp,
    reason = "every expected value is an exact small integer or power of two"
)]

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::uncertainty::{
    PropagationError, propagate_covariance, propagate_factor_covariance, validate_covariance,
    variance_budget,
};

fn matrix<T: RealField, const R: usize, const C: usize>(rows: [[f64; C]; R]) -> [[T; C]; R] {
    rows.map(|row| row.map(T::from_f64))
}

// L Lᵀ = [[4, 1], [1, 9]] from six independent sources; J C Jᵀ contracted
// by hand in integers is [[44, -1], [-1, 39]].
fn correlated<T: RealField>() {
    let factor = matrix::<T, 2, 6>([
        [1.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ]);
    let covariance = matrix::<T, 2, 2>([[4.0, 1.0], [1.0, 9.0]]);
    let jacobian = matrix::<T, 2, 2>([[1.0, 2.0], [3.0, -1.0]]);
    let expected = matrix::<T, 2, 2>([[44.0, -1.0], [-1.0, 39.0]]);
    assert_eq!(
        propagate_factor_covariance(&jacobian, &factor),
        Ok(expected)
    );
    assert_eq!(propagate_covariance(&jacobian, &covariance), Ok(expected));

    // Equal standard uncertainty 2 with correlation +1, 0 and -1 through
    // y = x1 - x2: variances 0, 8 and 16, by factor and by dense matrix.
    let gradient = [[T::ONE, -T::ONE]];
    for (factor, dense, variance) in [
        ([[2.0, 0.0], [2.0, 0.0]], [[4.0, 4.0], [4.0, 4.0]], 0.0),
        ([[2.0, 0.0], [0.0, 2.0]], [[4.0, 0.0], [0.0, 4.0]], 8.0),
        ([[2.0, 0.0], [-2.0, 0.0]], [[4.0, -4.0], [-4.0, 4.0]], 16.0),
    ] {
        let variance = [[T::from_f64(variance)]];
        assert_eq!(
            propagate_factor_covariance(&gradient, &matrix(factor)),
            Ok(variance)
        );
        assert_eq!(
            propagate_covariance(&gradient, &matrix(dense)),
            Ok(variance)
        );
    }
}

#[test]
fn correlated_joint_output_covariance() {
    correlated::<f32>();
    correlated::<f64>();
    correlated::<F32>();
    correlated::<F64>();
}

// Exact variance 1 from J = [L, 1, -L] with all-ones covariance, in every
// order: sequential addition of the projection returns 0 for two orders.
fn cancellation<T: RealField>(large: f64) {
    let large = T::from_f64(large);
    let factor = [[T::ONE], [T::ONE], [T::ONE]];
    let ones = [[T::ONE; 3]; 3];
    for gradient in [
        [large, T::ONE, -large],
        [T::ONE, large, -large],
        [large, -large, T::ONE],
        [-large, large, T::ONE],
        [-large, T::ONE, large],
        [T::ONE, -large, large],
    ] {
        assert_eq!(
            propagate_factor_covariance(&[gradient], &factor),
            Ok([[T::ONE]])
        );
        assert_eq!(propagate_covariance(&[gradient], &ones), Ok([[T::ONE]]));
    }
    // The Gram step: (L, 1)·(L, 1) = L² + 1 rounds once, to L² here.
    assert_eq!(
        propagate_factor_covariance(&[[T::ONE]], &[[large, T::ONE]]),
        Ok([[large * large]])
    );
}

#[test]
fn cancellation_keeps_the_exact_residual() {
    cancellation::<f32>(16_777_216.0);
    cancellation::<f64>(9_007_199_254_740_992.0);
    cancellation::<F32>(16_777_216.0);
    cancellation::<F64>(9_007_199_254_740_992.0);
}

#[test]
fn products_that_overflow_alone_but_cancel_are_kept() {
    // J = [MAX, -MAX], L = [[2], [2]]: each product overflows, the exact
    // projection is 0, so the variance is 0 instead of a refusal.
    let jacobian = [[f64::MAX, -f64::MAX]];
    assert_eq!(
        propagate_factor_covariance(&jacobian, &[[2.0], [2.0]]),
        Ok([[0.0]])
    );
    // A genuinely out-of-range result is refused.
    assert_eq!(
        propagate_factor_covariance(&[[f64::MAX]], &[[2.0]]),
        Err(PropagationError::Overflow)
    );
}

#[test]
fn propagation_rejects_invalid_inputs() {
    use PropagationError::{Asymmetric, EmptyDimension, NonFinite, NotPositiveSemidefinite};
    assert_eq!(
        propagate_factor_covariance::<f64, 0, 1, 1>(&[[]], &[]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 0, 1>(&[], &[[1.0]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance::<f64, 1, 1, 0>(&[[1.0]], &[[]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_covariance::<f64, 1, 0>(&[], &[[1.0]]),
        Err(EmptyDimension)
    );
    assert_eq!(
        propagate_factor_covariance(&[[0.0_f64]], &[[f64::NAN]]),
        Err(NonFinite)
    );
    assert_eq!(
        propagate_covariance(&[[f64::INFINITY]], &[[1.0]]),
        Err(NonFinite)
    );
    assert_eq!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 0.5], [0.25, 1.0]]),
        Err(Asymmetric { row: 1, column: 0 })
    );
    assert_eq!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 0.0], [0.0, -1.0]]),
        Err(NotPositiveSemidefinite { index: 1 })
    );
    // Correlation 2: indefinite, refused at the second pivot.
    assert!(matches!(
        propagate_covariance(&[[1.0_f64, 0.0]], &[[1.0, 2.0], [2.0, 1.0]]),
        Err(NotPositiveSemidefinite { .. })
    ));
    // Zero variance with nonzero covariance is indefinite too.
    assert!(matches!(
        validate_covariance(&[[0.0_f64, 1.0], [1.0, 0.0]]),
        Err(NotPositiveSemidefinite { .. })
    ));
}

#[test]
fn covariance_rank_allows_perfect_correlation() {
    // Rank 1: two inputs that are the same source.
    let rank = validate_covariance(&[[4.0_f64, 4.0], [4.0, 4.0]]).expect("PSD");
    assert_eq!(
        (rank.rank(), rank.dimension(), rank.is_full()),
        (1, 2, false)
    );
    // Rank 2 of 3: x3 = x1 + x2 for independent unit x1, x2.
    let rank =
        validate_covariance(&[[1.0_f64, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 2.0]]).expect("PSD");
    assert_eq!(rank.rank(), 2);
    assert!(
        validate_covariance(&[[2.0_f64, 1.0], [1.0, 2.0]])
            .expect("PD")
            .is_full()
    );
    assert_eq!(
        validate_covariance(&[[0.0_f64; 2]; 2])
            .expect("zero")
            .rank(),
        0
    );
}

#[test]
fn variance_budget_splits_the_total_into_signed_terms() {
    // g = [1, -2], C = [[4, 1], [1, 9]]: terms [[4, -2], [-2, 36]], total 36.
    let budget = variance_budget(&[1.0_f64, -2.0], &[[4.0, 1.0], [1.0, 9.0]]).expect("valid");
    assert_eq!(budget.terms(), &[[4.0, -2.0], [-2.0, 36.0]]);
    assert_eq!((budget.direct(0), budget.direct(1)), (4.0, 36.0));
    assert_eq!((budget.term(0, 1), budget.term(1, 0)), (-2.0, -2.0));
    assert_eq!((budget.share(0), budget.share(1)), (2.0, 34.0));
    assert_eq!(budget.total(), 36.0);
    assert_eq!(
        budget.total(),
        propagate_covariance(&[[1.0, -2.0]], &[[4.0, 1.0], [1.0, 9.0]]).expect("valid")[0][0]
    );
}

#[test]
fn propagation_allocates_nothing() {
    let (results, allocations) = measure(|| {
        (
            propagate_factor_covariance(&[[1.0_f64, -1.0]], &[[2.0], [-2.0]]),
            propagate_covariance(&[[1.0_f64, 2.0]], &[[4.0, 1.0], [1.0, 9.0]]),
            variance_budget(&[1.0_f64, 2.0], &[[4.0, 1.0], [1.0, 9.0]]).map(|b| b.total()),
        )
    });
    assert_eq!(results.0, Ok([[16.0]]));
    assert_eq!(results.1, Ok([[44.0]]));
    assert_eq!(results.2, Ok(44.0));
    assert_eq!(allocations, AllocationDelta::default());
}

#[test]
fn nan_and_scale_cannot_slip_past_validation() {
    use PropagationError::{NonFinite, NotPositiveSemidefinite};
    // NaN anywhere is refused before any comparison.
    assert_eq!(
        validate_covariance(&[[1.0_f64, f64::NAN], [f64::NAN, 1.0]]),
        Err(NonFinite)
    );
    // Correlation 1e300 / 1e-300 overflows while equilibrating: refused,
    // never compared as NaN.
    assert_eq!(
        validate_covariance(&[[1e-300_f64, 1e300], [1e300, 1e-300]]),
        Err(NotPositiveSemidefinite { index: 1 })
    );
    // A large unrelated variance must not hide correlation 10 between two
    // small inputs: the test runs on correlations, so it is scale-free.
    assert_eq!(
        validate_covariance(&[[1e10_f64, 0.0, 0.0], [0.0, 1e-10, 1e-9], [0.0, 1e-9, 1e-10]]),
        Err(NotPositiveSemidefinite { index: 2 })
    );
    // ... and must not make small independent inputs look rank-deficient.
    let rank = validate_covariance(&[[1e10_f64, 0.0, 0.0], [0.0, 1e-10, 0.0], [0.0, 0.0, 1.0]])
        .expect("diagonal");
    assert_eq!((rank.rank(), rank.is_full()), (3, true));
    // Equicorrelation -7/8 in three inputs: every pair is a valid
    // correlation, the matrix is not (eigenvalue 1 - 7/4 < 0).
    let off = -0.875_f64;
    assert_eq!(
        validate_covariance(&[[1.0, off, off], [off, 1.0, off], [off, off, 1.0]]),
        Err(NotPositiveSemidefinite { index: 2 })
    );
}

#[test]
fn dense_entries_are_correctly_rounded() {
    // Rank-one C = v vᵀ with v = [a, -b], J = [j, 1]: the exact variance is
    // (j a - b)², about 2.3e-28. Plain sums of the rounded products return
    // 0 or a negative variance; the exact terms round once to the nearest
    // double.
    let a = f64::from_bits(0x3FF2_19A1_0800_0000);
    let b = f64::from_bits(0x3FF2_FFB3_A000_0000);
    let j = f64::from_bits(0x3FF0_CB60_BAA4_C056);
    let covariance = [[a * a, -(a * b)], [-(a * b), b * b]];
    let expected = f64::from_bits(0x3A32_477C_2D1D_5521);
    assert_eq!(
        propagate_covariance(&[[j, 1.0]], &covariance),
        Ok([[expected]])
    );
    assert_eq!(
        variance_budget(&[j, 1.0], &covariance).map(|budget| budget.total()),
        Ok(expected)
    );
    // Factor form, #214's witness: J = [1 + ε, -1], L = [1 - ε, 1]ᵀ gives
    // J L = -ε² exactly and variance ε⁴.
    let epsilon = f64::EPSILON;
    assert_eq!(
        propagate_factor_covariance(&[[1.0 + epsilon, -1.0]], &[[1.0 - epsilon], [1.0]]),
        Ok([[epsilon * epsilon * epsilon * epsilon]])
    );
}

#[test]
fn terms_survive_out_of_range_pair_products() {
    let big = 2.0_f64.powi(700);
    let small = 2.0_f64.powi(-700);
    // g_k g_l = 2^1400 overflows; g_k C_kl g_l = 2^700 does not.
    let budget = variance_budget(&[big, big], &[[small, 0.0], [0.0, small]]).expect("in range");
    assert_eq!(budget.terms(), &[[big, 0.0], [0.0, big]]);
    assert_eq!(budget.total(), 2.0 * big);
    let budget =
        variance_budget(&[big, big], &[[small, -small], [-small, small]]).expect("in range");
    assert_eq!(budget.terms(), &[[big, -big], [-big, big]]);
    assert_eq!(
        (budget.share(0), budget.share(1), budget.total()),
        (0.0, 0.0, 0.0)
    );
    // g² = 2^-1200 underflows; g² C = 2^-200 is exact.
    let tiny = 2.0_f64.powi(-600);
    assert_eq!(
        propagate_covariance(&[[tiny]], &[[2.0_f64.powi(1000)]]),
        Ok([[2.0_f64.powi(-200)]])
    );
    // A single term beyond the range is refused.
    assert_eq!(
        propagate_covariance(&[[big]], &[[big]]),
        Err(PropagationError::Overflow)
    );
}

#[test]
fn shares_are_rounded_from_exact_terms() {
    // Rounding the two terms first and then summing gives one ulp more.
    let gradient = [
        f64::from_bits(0x3FF7_6BE7_0000_0000),
        f64::from_bits(0x3FFC_7A5C_0000_0000),
    ];
    let correlation = f64::from_bits(0x3FDE_E157_403E_0A80);
    let budget =
        variance_budget(&gradient, &[[1.0, correlation], [correlation, 1.0]]).expect("valid");
    assert_eq!(budget.share(0).to_bits(), 0x400B_3328_3D66_50AF);
}

#[test]
fn semidefinite_tolerance_sits_between_rounding_and_indefiniteness() {
    use PropagationError::NotPositiveSemidefinite;
    // Equicorrelation ρ in three inputs has least eigenvalue 1 + 2ρ. The
    // tolerance δ = 24ε accepts -8ε and refuses -128ε and -512ε.
    let equicorrelated = |offset: f64| {
        let r = -0.5 - offset;
        [[1.0, r, r], [r, 1.0, r], [r, r, 1.0]]
    };
    let rank = validate_covariance(&equicorrelated(2.0_f64.powi(-50))).expect("within rounding");
    assert_eq!(rank.rank(), 2);
    for offset in [2.0_f64.powi(-46), 2.0_f64.powi(-44)] {
        assert_eq!(
            validate_covariance(&equicorrelated(offset)),
            Err(NotPositiveSemidefinite { index: 2 })
        );
    }
    // Two inputs: correlation 1 + 4ε is rounding, 1 + 64ε is not.
    let pair = |r: f64| [[1.0, r], [r, 1.0]];
    assert_eq!(
        validate_covariance(&pair(1.0 + 4.0 * f64::EPSILON))
            .map(tyche_core::uncertainty::CovarianceRank::rank),
        Ok(1)
    );
    assert_eq!(
        validate_covariance(&pair(1.0 + 64.0 * f64::EPSILON)),
        Err(NotPositiveSemidefinite { index: 1 })
    );
    // Rank: a second pivot 1 - r² of about 2^-40 is kept, and of about
    // 2^-50 (4ε) is below δ = 14ε.
    assert_eq!(
        validate_covariance(&pair(1.0 - 2.0_f64.powi(-41)))
            .map(tyche_core::uncertainty::CovarianceRank::rank),
        Ok(2)
    );
    assert_eq!(
        validate_covariance(&pair(1.0 - 2.0_f64.powi(-51)))
            .map(tyche_core::uncertainty::CovarianceRank::rank),
        Ok(1)
    );
    // A correctly rounded rank-2 Gram whose rounded correlation matrix has
    // eigenvalue about -0.57ε: accepted, rank 2.
    let witness = [
        [
            0.894_029_061_005_690_2,
            1.001_869_557_044_712_7,
            -0.015_760_343_566_761_14,
        ],
        [
            1.001_869_557_044_712_7,
            1.213_271_536_675_292,
            0.141_674_875_471_983_87,
        ],
        [
            -0.015_760_343_566_761_14,
            0.141_674_875_471_983_87,
            0.280_643_226_533_237_4,
        ],
    ];
    assert_eq!(
        validate_covariance(&witness).map(tyche_core::uncertainty::CovarianceRank::rank),
        Ok(2)
    );
}

// Deterministic SplitMix64 values in [-1, 1).
struct Values(u64);

impl Values {
    #[expect(clippy::cast_precision_loss, reason = "53 random bits")]
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut mixed = self.0;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        mixed ^= mixed >> 31;
        (mixed >> 11) as f64 * 2.0_f64.powi(-52) - 1.0
    }
}

// Covariances L Lᵀ with an N × R factor, each entry correctly rounded,
// are accepted with rank R.
fn rounded_grams<T: RealField + eunomia::RealElement, const N: usize, const R: usize>(
    values: &mut Values,
) {
    for _ in 0..2000 {
        let factor: [[T; R]; N] =
            core::array::from_fn(|_| core::array::from_fn(|_| T::from_f64(values.next())));
        let covariance: [[T; N]; N] = core::array::from_fn(|row| {
            core::array::from_fn(|column| T::fused_dot(&factor[row], &factor[column]))
        });
        assert_eq!(
            validate_covariance(&covariance).map(tyche_core::uncertainty::CovarianceRank::rank),
            Ok(R),
            "{factor:?}"
        );
    }
}

#[test]
fn rounded_rank_deficient_covariances_are_accepted() {
    let mut values = Values(0x7E57_C0DE);
    rounded_grams::<f64, 3, 2>(&mut values);
    rounded_grams::<f32, 3, 2>(&mut values);
    rounded_grams::<f64, 8, 7>(&mut values);
    rounded_grams::<f32, 8, 7>(&mut values);
}

#[test]
fn every_contraction_keeps_its_cancelling_residual() {
    // Factor Gram: (2^27, 1, 2^27)·(2^27, 1, -2^27) is exactly 1.
    let large = 2.0_f64.powi(27);
    let output = propagate_factor_covariance(
        &[[1.0, 0.0], [0.0, 1.0]],
        &[[large, 1.0, large], [large, 1.0, -large]],
    )
    .expect("in range");
    assert_eq!(output[0][1], 1.0);
    // A budget cross term whose correct rounding needs the residual of
    // g_0 g_1: rounding g_0 g_1 first gives one ulp more.
    let gradient = [
        f64::from_bits(0x3FFB_E3ED_1EF2_A4F1),
        f64::from_bits(0x3FFE_5446_552B_82F7),
    ];
    let cross = f64::from_bits(0x3FFF_9270_B8B3_33A9);
    let budget = variance_budget(&gradient, &[[4.0, cross], [cross, 4.0]]).expect("valid");
    assert_eq!(budget.term(0, 1).to_bits(), 0x401A_14A1_0142_0A86);
    assert_eq!(budget.shares(), &[budget.share(0), budget.share(1)]);
}

#[test]
fn overflow_is_judged_per_term() {
    // One term 2^1200 with a finite pair product 2^600 · 1: refused.
    let big = 2.0_f64.powi(600);
    assert_eq!(
        propagate_covariance(&[[big]], &[[1.0]]),
        Err(PropagationError::Overflow)
    );
    // Terms ±2^1500 that cancel: the dense variance is 0, but the budget
    // cannot represent its terms.
    let gradient = [2.0_f64.powi(1000), 2.0_f64.powi(1000)];
    let small = 2.0_f64.powi(-500);
    let covariance = [[small, -small], [-small, small]];
    assert_eq!(propagate_covariance(&[gradient], &covariance), Ok([[0.0]]));
    assert_eq!(
        variance_budget(&gradient, &covariance),
        Err(PropagationError::Overflow)
    );
}

#[test]
fn validation_pins_tolerance_index_and_nan() {
    use PropagationError::{NotPositiveSemidefinite, Overflow};
    use tyche_core::uncertainty::CovarianceRank;
    let epsilon = f64::EPSILON;
    // Equicorrelation -1/2 - t in three inputs has least eigenvalue -2t;
    // δ = 24ε: -20ε (about -0.83δ) is accepted, -40ε (about -1.67δ) refused.
    let equicorrelated = |offset: f64| {
        let r = -0.5 - offset;
        [[1.0, r, r], [r, 1.0, r], [r, r, 1.0]]
    };
    assert_eq!(
        validate_covariance(&equicorrelated(10.0 * epsilon)).map(CovarianceRank::rank),
        Ok(2)
    );
    assert_eq!(
        validate_covariance(&equicorrelated(20.0 * epsilon)),
        Err(NotPositiveSemidefinite { index: 2 })
    );
    // A leading zero-variance input: δ counts the three active inputs (24ε,
    // not 36ε), and the refusal names the original index.
    let r = -0.5 - 15.0 * epsilon;
    let padded = [
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, r, r],
        [0.0, r, 1.0, r],
        [0.0, r, r, 1.0],
    ];
    assert_eq!(
        validate_covariance(&padded),
        Err(NotPositiveSemidefinite { index: 3 })
    );
    // An overflowing correlation beside a zero one leaves a NaN pivot.
    let nan_pivot = [[1e-300, 0.0, 1e300], [0.0, 1.0, 0.0], [1e300, 0.0, 1e-300]];
    assert_eq!(
        validate_covariance(&nan_pivot),
        Err(NotPositiveSemidefinite { index: 2 })
    );
    // J L = 2^600 is finite; its Gram entry 2^1200 is not.
    assert_eq!(
        propagate_factor_covariance(&[[2.0_f64.powi(600)]], &[[1.0]]),
        Err(Overflow)
    );
}

// Entries built to sit at or near a rounding midpoint: J_0 = [2^a_k],
// J_1 = [±2^a_k], C = diag(|p_k| / 4^a_k), so entry (0, 1) is exactly
// p_0 + p_1 + p_2 for a main part, a half-ulp step and a tiny term. Every
// dense entry must equal Eunomia's correctly rounded sum of the pieces.
fn near_ties<T: RealField + eunomia::RealElement>(precision: i32, tiny_steps: &[i32]) {
    let mut values = Values(0x71E5);
    let two = |power: i32| T::from_f64(2.0_f64.powi(power));
    for case in 0..600 {
        let mains = [
            T::ONE,
            T::from_f64(2.0) - two(1 - precision),
            T::ONE + T::from_f64(values.next().abs()),
        ];
        for (index, &main) in mains.iter().enumerate() {
            for &tiny_step in tiny_steps {
                let scale = two((case % 41) - 20);
                // Half the gap at the main part: 2^-(p+1) in [1, 2), and
                // 2^-(p+2) below 1.
                let half = if index == 0 && case % 2 == 0 {
                    -two(-precision - 2)
                } else if case % 2 == 0 {
                    two(-precision - 1)
                } else {
                    -two(-precision - 1)
                };
                let tiny = if case % 3 == 0 {
                    -two(-precision - 1 - tiny_step)
                } else {
                    two(-precision - 1 - tiny_step)
                };
                let pieces = [main * scale, half * scale, tiny * scale];
                let powers: [i32; 3] =
                    core::array::from_fn(|k| (case + i32::try_from(k).expect("small")) % 4);
                let first: [T; 3] = core::array::from_fn(|k| two(powers[k]));
                let second: [T; 3] = core::array::from_fn(|k| {
                    if pieces[k] < T::ZERO {
                        -first[k]
                    } else {
                        first[k]
                    }
                });
                let diagonal: [T; 3] =
                    core::array::from_fn(|k| pieces[k].abs() / two(2 * powers[k]));
                let covariance: [[T; 3]; 3] = core::array::from_fn(|row| {
                    core::array::from_fn(|column| {
                        if row == column {
                            diagonal[row]
                        } else {
                            T::ZERO
                        }
                    })
                });
                let output = propagate_covariance(&[first, second], &covariance).expect("valid");
                let cross = T::fused_sum(&pieces);
                let square = T::fused_sum(&pieces.map(eunomia::NumericElement::abs));
                assert_eq!(output[0][1], cross, "{pieces:?}");
                assert_eq!(output[1][0], cross, "{pieces:?}");
                assert_eq!(output[0][0], square, "{pieces:?}");
                // Negated: the midpoints mirror below zero, where the gap
                // below a power of two is the larger one.
                let negative =
                    propagate_covariance(&[first.map(|value| -value), second], &covariance)
                        .expect("valid");
                assert_eq!(negative[0][1], -cross, "{pieces:?}");
            }
        }
    }
}

#[test]
fn entries_at_rounding_midpoints_are_correctly_rounded() {
    near_ties::<f64>(52, &[1, 2, 5, 20, 40, 53, 60, 80, 100, 200, 400]);
    near_ties::<f32>(23, &[1, 2, 5, 20, 23, 24, 40, 60]);
}

#[test]
fn guarded_overflow_and_structural_zeros() {
    // A term (2^520)²·2^600 has all three pairwise products out of range:
    // refused as in 0.7.10, though the two stages could carry it.
    let big = 2.0_f64.powi(600);
    let covariance = [[big, big, 0.0], [big, big, 0.0], [0.0, 0.0, 1.0]];
    let side = 2.0_f64.powi(520);
    assert_eq!(
        propagate_covariance(&[[side, -side, 1.0]], &covariance),
        Err(PropagationError::Overflow)
    );
    // Outputs that share no correlated input have exact zero covariance,
    // +0, without the exact path.
    let output = propagate_covariance(
        &[[1.0_f64, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0, 0.0, 3.0]],
        &[[4.0, 0.0, 0.0], [0.0, 9.0, 0.0], [0.0, 0.0, 1.0]],
    )
    .expect("valid");
    assert_eq!(output, [[4.0, 0.0, 0.0], [0.0, 36.0, 0.0], [0.0, 0.0, 9.0]]);
    assert!(output[1][0].is_sign_positive() && output[2][1].is_sign_positive());
    // With negative zeros the exact path would give -0; a structural zero is +0.
    let output = propagate_covariance(&[[1.0_f64, -0.0], [-0.0, 1.0]], &[[1.0, -0.0], [-0.0, 1.0]])
        .expect("valid");
    assert!(output[1][0] == 0.0 && output[1][0].is_sign_positive());
}
