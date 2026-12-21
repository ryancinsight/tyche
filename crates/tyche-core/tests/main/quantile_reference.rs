//! Independent named-estimator, exact-rank and selection witnesses.

use core::num::{NonZeroU64, NonZeroUsize};
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::statistics::{
    EmpiricalProbability, OrderError, SelectionSample, SortedSample, UnitProbability,
    binary_upper_tail_index, floor_quantiles_in_place,
};

fn probability(numerator: u64, denominator: u64) -> EmpiricalProbability {
    EmpiricalProbability::new(
        numerator,
        NonZeroU64::new(denominator).expect("positive denominator"),
    )
    .expect("probability in range")
}

fn named_fixture<T: RealField>() {
    let values = [1.0, 2.0, 3.0, 4.0].map(T::from_f64);
    let sorted = SortedSample::new(&values).expect("sorted finite sample");
    // Independent hand calculations from the H&F definitions. In particular,
    // type 7 and the conventional median agree at 1/2, but type 1 and the
    // legacy floor rank must not be substituted for either one.
    for (numerator, expected_empirical, expected_floor, expected_linear) in [
        (0, 1.0, 1.0, 1.0),
        (1, 1.0, 2.0, 1.75),
        (2, 2.0, 3.0, 2.5),
        (3, 3.0, 4.0, 3.25),
        (4, 4.0, 4.0, 4.0),
    ] {
        let p = probability(numerator, 4);
        assert_eq!(
            sorted.empirical_quantile(p),
            T::from_f64(expected_empirical)
        );
        assert_eq!(sorted.floor_rank_quantile(p), T::from_f64(expected_floor));
        assert_eq!(sorted.linear_quantile_with(p), T::from_f64(expected_linear));
        let mut scrambled = [values[3], values[0], values[2], values[1]];
        let mut selected = SelectionSample::new(&mut scrambled).expect("finite");
        assert_eq!(
            selected.empirical_quantile(p),
            T::from_f64(expected_empirical)
        );
        assert_eq!(selected.floor_rank_quantile(p), T::from_f64(expected_floor));
        assert_eq!(
            selected.linear_quantile_with(p),
            T::from_f64(expected_linear)
        );
    }
    let mut scrambled = [values[3], values[0], values[2], values[1]];
    let mut selected = SelectionSample::new(&mut scrambled).expect("finite");
    assert_eq!(selected.median(), T::from_f64(2.5));
    assert_eq!(sorted.median(), T::from_f64(2.5));
}

#[test]
fn named_estimators_all_four_scalars() {
    named_fixture::<f32>();
    named_fixture::<f64>();
    named_fixture::<F32>();
    named_fixture::<F64>();
}

fn exact_boundary_fixture<T: RealField>() {
    let values = [T::ZERO, T::ONE];
    let sample = SortedSample::new(&values).expect("finite sorted");
    let below_half = probability(u64::MAX / 2, u64::MAX);
    let above_half = probability((u64::MAX / 2) + 1, u64::MAX);
    assert_eq!(sample.empirical_quantile(below_half), T::ZERO);
    assert_eq!(sample.empirical_quantile(above_half), T::ONE);
    assert_eq!(sample.floor_rank_quantile(below_half), T::ZERO);
    assert_eq!(sample.floor_rank_quantile(above_half), T::ONE);
    let symmetric = [-T::ONE, T::ONE];
    let sample = SortedSample::new(&symmetric).expect("finite sorted");
    // Q = 2p-1 = +/-1/(2^64-1), not zero after two near-half weights round.
    let residual = T::from_f64(1.0 / 18_446_744_073_709_551_615.0);
    assert_eq!(sample.linear_quantile_with(below_half), -residual);
    assert_eq!(sample.linear_quantile_with(above_half), residual);
    let tail = [-T::ONE, T::ZERO];
    let sample = SortedSample::new(&tail).expect("finite sorted");
    assert_eq!(
        sample.linear_quantile_with(probability(u64::MAX - 1, u64::MAX)),
        -residual,
    );
}

#[test]
fn exact_ranks_and_complementary_weights_all_four_scalars() {
    exact_boundary_fixture::<f32>();
    exact_boundary_fixture::<f64>();
    exact_boundary_fixture::<F32>();
    exact_boundary_fixture::<F64>();
}

#[test]
fn pure_floor_rank_supports_nonfloating_observations_and_large_counts() {
    let three = NonZeroUsize::new(3).expect("nonzero");
    assert_eq!(probability(0, 1).floor_rank_index(three), 0);
    assert_eq!(probability(1, 1).floor_rank_index(three), 2);
    assert_eq!(probability(1, 2).floor_rank_index(three), 1);
    let count = NonZeroUsize::MAX;
    let p = probability(1, 2);
    assert_eq!(p.floor_rank_index(count), usize::MAX / 2);
    assert_eq!(p.numerator(), 1);
    assert_eq!(p.denominator().get(), 2);
}

fn batch_fixture<T: RealField>() {
    let values = [9.0, 1.0, 4.0, 1.0, -3.0, 0.0, 7.0, 2.0].map(T::from_f64);
    // Sorted independently: [-3, 0, 1, 1, 2, 4, 7, 9]. Requests include
    // increasing ranks, repeated ranks, a decreasing reset and endpoints.
    let probabilities = [0, 2, 2, 6, 8, 1, 4, 0, 8].map(|n| probability(n, 8));
    let expected = [-3.0, 1.0, 1.0, 7.0, 9.0, 0.0, 2.0, -3.0, 9.0].map(T::from_f64);
    let mut selected_values = values;
    let (actual, allocations) = measure(|| {
        let mut sample = SelectionSample::new(&mut selected_values).expect("finite");
        sample.floor_rank_quantiles(probabilities)
    });
    assert_eq!(actual, expected);
    assert_eq!(allocations, AllocationDelta::default());
    let mut unchanged = values;
    let output = SelectionSample::new(&mut unchanged)
        .expect("finite")
        .floor_rank_quantiles([]);
    assert_eq!(output, []);
    assert_eq!(unchanged, values);
}

#[test]
fn batched_selection_reuses_suffixes_and_allocates_nothing() {
    batch_fixture::<f32>();
    batch_fixture::<f64>();
    batch_fixture::<F32>();
    batch_fixture::<F64>();
}

#[test]
fn every_small_binary_sample_matches_independent_full_sort() {
    for code in 0_u32..256 {
        let mut data = [0.0_f64; 8];
        for (index, value) in data.iter_mut().enumerate() {
            *value = f64::from((code >> index) & 1);
        }
        for n in 1..=8 {
            let mut sorted = data;
            sorted[..n].sort_unstable_by(f64::total_cmp);
            let mut sample = SelectionSample::new(&mut data[..n]).expect("finite");
            for numerator in 0_u32..=8 {
                let p = probability(u64::from(numerator), 8);
                let count = u32::try_from(n).expect("small count");
                let floor = usize::try_from((count * numerator) / 8)
                    .expect("small rank")
                    .min(n - 1);
                let empirical = usize::try_from((count * numerator).div_ceil(8).saturating_sub(1))
                    .expect("small rank");
                let rank = f64::from(count - 1) * f64::from(numerator) / 8.0;
                let lower = usize::try_from(((count - 1) * numerator) / 8).expect("small rank");
                let weight = rank - f64::from(u32::try_from(lower).expect("small rank"));
                let expected =
                    sorted[lower] * (1.0 - weight) + sorted[(lower + 1).min(n - 1)] * weight;
                assert_eq!(
                    sample.floor_rank_quantile(p).to_bits(),
                    sorted[floor].to_bits()
                );
                assert_eq!(
                    sample.empirical_quantile(p).to_bits(),
                    sorted[empirical].to_bits()
                );
                assert_eq!(sample.linear_quantile_with(p).to_bits(), expected.to_bits());
            }
        }
    }
}

#[test]
fn validation_precedes_mutation_and_float_settings_are_checked() {
    assert_eq!(
        SelectionSample::<f64>::new(&mut []).err(),
        Some(OrderError::Empty)
    );
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut values = [4.0, bad, 1.0, 2.0];
        let before = values.map(f64::to_bits);
        assert_eq!(
            SelectionSample::new(&mut values).err(),
            Some(OrderError::NonFinite { index: 1 })
        );
        assert_eq!(values.map(f64::to_bits), before);
    }
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.01, 1.01] {
        assert_eq!(
            UnitProbability::new(invalid),
            Err(OrderError::InvalidProbability)
        );
    }
    for invalid in [f64::NAN, f64::INFINITY, -0.01, 100.01] {
        assert_eq!(
            UnitProbability::from_percent(invalid),
            Err(OrderError::InvalidProbability)
        );
    }
    assert_eq!(
        UnitProbability::from_percent(25.0)
            .expect("valid")
            .fraction()
            .to_bits(),
        0.25_f64.to_bits()
    );
    assert_eq!(
        UnitProbability::new(f64::from_bits(1))
            .expect("subnormal")
            .fraction()
            .to_bits(),
        1
    );
    let values = [1.0_f64, 2.0, 3.0, 4.0];
    let sample = SortedSample::new(&values).expect("sorted");
    assert_eq!(
        sample
            .linear_quantile_with(UnitProbability::from_percent(25.0).expect("valid"))
            .to_bits(),
        1.75_f64.to_bits()
    );
}

#[test]
fn interpolation_preserves_extrema_and_subnormal_results() {
    let extremes = [-f64::MAX, f64::MAX];
    let sample = SortedSample::new(&extremes).expect("finite");
    assert_eq!(
        sample.linear_quantile_with(probability(0, 1)).to_bits(),
        (-f64::MAX).to_bits()
    );
    assert_eq!(
        sample.linear_quantile_with(probability(1, 1)).to_bits(),
        (f64::MAX).to_bits()
    );
    assert_eq!(
        sample.linear_quantile_with(probability(1, 2)).to_bits(),
        (0.0_f64).to_bits()
    );
    assert_eq!(
        sample.linear_quantile_with(probability(1, 4)).to_bits(),
        (-f64::MAX / 2.0).to_bits()
    );
    assert_eq!(
        sample.linear_quantile_with(probability(3, 4)).to_bits(),
        (f64::MAX / 2.0).to_bits()
    );
    for (lo, hi, numerator, denominator, expected) in [
        (1, 1, 1, 4, 1),
        (1, 3, 1, 4, 2),
        (0, 1, 2, 3, 1),
        (1, 2, 1, 3, 1),
        (1, 4, 3, 5, 3),
    ] {
        let values = [f64::from_bits(lo), f64::from_bits(hi)];
        let actual = SortedSample::new(&values)
            .expect("finite")
            .linear_quantile_with(probability(numerator, denominator));
        assert_eq!(actual.to_bits(), expected);
        let values = [
            f32::from_bits(u32::try_from(lo).expect("small bits")),
            f32::from_bits(u32::try_from(hi).expect("small bits")),
        ];
        let actual = SortedSample::new(&values)
            .expect("finite")
            .linear_quantile_with(probability(numerator, denominator));
        assert_eq!(u64::from(actual.to_bits()), expected);
    }
    let values = [0.0_f32, f32::MAX];
    let tiny_probability = UnitProbability::new(2.0_f64.powi(-150)).expect("valid");
    let actual = SortedSample::new(&values)
        .expect("finite")
        .linear_quantile_with(tiny_probability);
    assert_eq!(actual.to_bits(), 0x347f_ffff); // (2-2^-23) * 2^-23, exactly in f32.
}

#[test]
fn float_midpoint_neighbors_preserve_cancellation_residual() {
    let values = [-f64::MAX, f64::MAX];
    let sample = SortedSample::new(&values).expect("finite");
    for p in [0.5_f64.next_down(), 0.5_f64.next_up()] {
        let expected = f64::MAX * (2.0 * p - 1.0);
        let actual = sample.linear_quantile_with(UnitProbability::new(p).expect("valid"));
        assert_eq!(actual.to_bits(), expected.to_bits());
    }
}

#[test]
fn binary32_weights_are_not_narrowed_before_cancellation() {
    // Independent exact rational calculation of the stored binary32 endpoints
    // gives 0x3ca72ef7. Rounding the 1/7 coefficient to binary32 first produces
    // 0x3ca72f00, nine ulps away despite a representable finite result.
    let values = [-0.571_428_6_f32, 3.571_428_5_f32];
    let actual = SortedSample::new(&values)
        .expect("finite sorted")
        .linear_quantile_with(probability(1, 7));
    assert_eq!(actual.to_bits(), 0x3ca7_2ef7);
    let wrappers = values.map(F32);
    let actual = SortedSample::new(&wrappers)
        .expect("finite sorted")
        .linear_quantile_with(probability(1, 7));
    assert_eq!(actual.0.to_bits(), 0x3ca7_2ef7);
}

fn subnormal_tie_fixture<T: RealField>(minimum: T) {
    let above_half = probability((u64::MAX / 2) + 1, u64::MAX);
    let below_half = probability(u64::MAX / 2, u64::MAX);
    let values = [T::ZERO, minimum];
    let sample = SortedSample::new(&values).expect("finite sorted");
    assert_eq!(sample.linear_quantile_with(above_half), minimum);
    assert_eq!(sample.linear_quantile_with(below_half), T::ZERO);
    let values = [minimum, minimum + minimum];
    let sample = SortedSample::new(&values).expect("finite sorted");
    assert_eq!(sample.linear_quantile_with(below_half), minimum);
    assert_eq!(sample.linear_quantile_with(above_half), minimum + minimum);
    let values = [-minimum, T::ZERO];
    let sample = SortedSample::new(&values).expect("finite sorted");
    let rounded = sample.linear_quantile_with(above_half);
    assert_eq!(rounded, T::ZERO);
    assert!(rounded.is_sign_negative());
}

#[test]
fn rational_subnormal_ties_are_decided_before_float_rounding() {
    subnormal_tie_fixture(f32::from_bits(1));
    subnormal_tie_fixture(f64::from_bits(1));
    subnormal_tie_fixture(F32(f32::from_bits(1)));
    subnormal_tie_fixture(F64(f64::from_bits(1)));
}

fn floating_subnormal_tie_fixture<T: RealField>(minimum: T) {
    // Exact IEEE probability bits. In each case units*p is just above 1/2.
    // The first weight has denominator 2^54; the second needs 2^70 and cannot
    // be stored as EmpiricalProbability. A rounded normalized product would
    // land on 1/2 before scaling back and spuriously return zero.
    for (units, bits) in [
        (3_i64, 0x3fc5_5555_5555_5556),
        (65_537, 0x3edf_ffe0_001f_ffe1),
    ] {
        let p = f64::from_bits(bits);
        let checked = UnitProbability::new(p).expect("finite fraction");
        let values = [T::ZERO, minimum * T::from_integer(units)];
        let sample = SortedSample::new(&values).expect("finite sorted");
        assert_eq!(sample.linear_quantile_with(checked), minimum);
        assert_eq!(sample.linear_fraction(p).expect("valid fraction"), minimum);
        let mut reversed = [values[1], values[0]];
        assert_eq!(
            SelectionSample::new(&mut reversed)
                .expect("finite")
                .linear_quantile_with(checked),
            minimum,
        );
        // The same contribution added to -1 subnormal unit lies just above
        // -1/2. It must round to signed negative zero, rather than -minimum.
        let signed = [-minimum, minimum * T::from_integer(units - 1)];
        let rounded = SortedSample::new(&signed)
            .expect("finite sorted")
            .linear_quantile_with(checked);
        assert_eq!(rounded, T::ZERO);
        assert!(rounded.is_sign_negative());
    }
}

#[test]
fn floating_subnormal_ties_are_decided_before_float_rounding() {
    floating_subnormal_tie_fixture(f32::from_bits(1));
    floating_subnormal_tie_fixture(f64::from_bits(1));
    floating_subnormal_tie_fixture(F32(f32::from_bits(1)));
    floating_subnormal_tie_fixture(F64(f64::from_bits(1)));
}

#[test]
fn published_binary_fraction_preserves_its_exact_rank_branch() {
    // Binary64 0.1 is exactly 3602879701896397 / 2^55. Multiplying by
    // last_index=10 gives exact rank 1+2^-54, but rounded binary64 rank 1.
    // The 0.6.1 entry point retains the former; the named floating-rank
    // bridge deliberately specifies the latter. Do not alias these APIs.
    let values = [0.0_f64, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    let sample = SortedSample::new(&values).expect("finite sorted");
    assert_eq!(
        sample.linear_fraction(0.1).expect("valid").to_bits(),
        2.0_f64.powi(-54).to_bits(),
    );
    assert_eq!(
        sample
            .linear_quantile_with(UnitProbability::new(0.1).expect("valid"))
            .to_bits(),
        0.0_f64.to_bits(),
    );
    assert_eq!(
        sample
            .linear_fraction(-0.0)
            .expect("valid endpoint")
            .to_bits(),
        values[0].to_bits(),
    );
    assert_eq!(
        sample
            .linear_fraction(1.0)
            .expect("valid endpoint")
            .to_bits(),
        values[10].to_bits(),
    );
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.1, 1.1] {
        assert_eq!(
            sample.linear_fraction(invalid),
            Err(OrderError::InvalidProbability)
        );
    }
}

#[test]
fn published_tail_and_free_selection_apis_remain_available() {
    assert_eq!(binary_upper_tail_index(0.1, 10), Ok(8));
    assert_eq!(probability(1, 10).upper_tail_index(10), Some(9));
    assert_eq!(probability(1, 10).upper_tail_index(0), None);
    let mut values = [4.0_f64, 1.0, 3.0, 2.0];
    let requests = [
        probability(1, 1),
        probability(1, 4),
        probability(1, 4),
        probability(0, 1),
    ];
    assert_eq!(
        floor_quantiles_in_place(&mut values, requests)
            .expect("finite sample")
            .map(f64::to_bits),
        [4.0_f64, 2.0, 2.0, 1.0].map(f64::to_bits),
    );
}

/// Exact `(l·(d - r) + u·r) / d` rounded once to binary64, for endpoints
/// `l = a·2^e`, `u = b·2^e` with integer `a`, `b` below 2^54 in magnitude and
/// `d` below 2^6. The numerator is exact in `i128`; the quotient keeps 60
/// extra bits plus a sticky bit, so one integer-to-float conversion rounds it
/// correctly. Independent of the provider kernel.
#[expect(clippy::cast_precision_loss, reason = "single final rounding")]
fn exact_interpolation(a: i64, b: i64, exponent: i32, remainder: u64, denominator: u64) -> f64 {
    let numerator =
        i128::from(a) * i128::from(denominator - remainder) + i128::from(b) * i128::from(remainder);
    let shifted = numerator.unsigned_abs() << 60;
    let divisor = u128::from(denominator);
    let sticky = u128::from(shifted % divisor != 0);
    let magnitude = ((shifted / divisor) | sticky) as f64 * 2.0_f64.powi(exponent - 60);
    if numerator < 0 { -magnitude } else { magnitude }
}

#[test]
fn opposite_sign_near_zero_interpolation_keeps_residual_and_sign() {
    // tyche #224 rows: l/4 + 3u/4 with exact dyadic weights.
    let quarter = probability(3, 4);
    for (lower, upper, expected) in [
        (
            -f64::from_bits(0x4008_0000_0000_0003),
            f64::from_bits(0x3FF0_0000_0000_0001),
            -0.75 * f64::EPSILON,
        ),
        (
            -f64::from_bits(0x4008_0000_0000_0003),
            f64::from_bits(0x3FF0_0000_0000_0003),
            0.75 * f64::EPSILON,
        ),
        (
            -3.0,
            f64::from_bits(0x3FF0_0000_0000_0001),
            0.75 * f64::EPSILON,
        ),
    ] {
        let values = [lower, upper];
        let sample = SortedSample::new(&values).expect("finite sorted");
        assert_eq!(
            sample.linear_quantile(quarter).to_bits(),
            expected.to_bits(),
            "{lower:e} {upper:e}"
        );
    }

    // Randomized: binary-exact endpoints straddling zero near cancellation,
    // dyadic and non-dyadic denominators. Dyadic weights are exact, so the
    // result is the correctly rounded value; other denominators are within
    // one unit in the last place. A nonzero exact result never becomes zero
    // or changes sign.
    let mut state = 0xD1B5_4A32_D192_ED03_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..100_000 {
        let denominator = 2 + next() % 62;
        let remainder = 1 + next() % (denominator - 1);
        let complement = denominator - remainder;
        // Choose u, then l ≈ -u·r/c so the exact result is near zero.
        #[expect(clippy::cast_possible_wrap, reason = "53-bit value")]
        let b = ((next() >> 11) | (1 << 52)) as i64;
        let balance = i64::try_from(i128::from(b) * i128::from(remainder) / i128::from(complement))
            .expect("below 2^59");
        let jitter = i64::try_from(next() % 7).expect("below 7");
        let a = jitter - 3 - balance;
        if a >= b {
            continue;
        }
        let exponent = -52 - (next() % 40) as i32;
        #[expect(clippy::cast_precision_loss, reason = "a and b are below 2^54")]
        let (lower, upper) = (
            a as f64 * 2.0_f64.powi(exponent),
            b as f64 * 2.0_f64.powi(exponent),
        );
        // The endpoints must be exactly representable for the oracle to apply.
        #[expect(clippy::cast_possible_truncation, reason = "round-trip check")]
        if (lower / 2.0_f64.powi(exponent)) as i64 != a {
            continue;
        }
        let expected = exact_interpolation(a, b, exponent, remainder, denominator);
        let values = [lower, upper];
        let sample = SortedSample::new(&values).expect("finite sorted");
        let actual = sample.linear_quantile(probability(remainder, denominator));
        if denominator.is_power_of_two() {
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "{a} {b} {remainder}/{denominator}"
            );
        } else {
            let ulp = f64::from_bits(expected.abs().to_bits() + 1) - expected.abs();
            assert!(
                (actual - expected).abs() <= ulp,
                "{a} {b} {remainder}/{denominator}"
            );
        }
        assert_eq!(actual == 0.0, expected == 0.0);
        if expected != 0.0 {
            assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
        }
    }
}

#[test]
fn binary_probabilities_below_one_half_keep_near_zero_results() {
    // A binary64 probability such as 0.3 reduces to r/2^54 with a 53-bit r
    // whose complement needs 54 bits (judge repro on #238).
    let values = [-0.428_571_428_571_428_7_f64, 1.000_000_000_000_000_4];
    let sample = SortedSample::new(&values).expect("finite sorted");
    let (numerator, shift) = (5_404_319_552_844_595_u64, 54);
    #[expect(clippy::cast_precision_loss, reason = "53-bit numerator")]
    let p = numerator as f64 * 2.0_f64.powi(-shift);
    assert_eq!(p.to_bits(), 0.3_f64.to_bits());
    // Exact l + p(u - l): both endpoints are integer multiples of 2^-54.
    let fine = 2.0_f64.powi(-54);
    #[expect(clippy::cast_possible_truncation, reason = "exact integer multiples")]
    let (a, b) = ((values[0] / fine) as i128, (values[1] / fine) as i128);
    let exact = a * ((1_i128 << shift) - i128::from(numerator)) + b * i128::from(numerator);
    #[expect(
        clippy::cast_precision_loss,
        reason = "one rounding of the exact numerator"
    )]
    let expected = exact as f64 * 2.0_f64.powi(-54 - shift);
    let unit = 2.0_f64.powi(-52);
    assert!(expected != 0.0 && expected.is_sign_positive());
    let unit_probability = UnitProbability::new(0.3).expect("in range");
    assert_eq!(
        sample.linear_quantile_with(unit_probability).to_bits(),
        expected.to_bits()
    );
    assert_eq!(
        sample.linear_fraction(0.3).expect("in range").to_bits(),
        expected.to_bits()
    );
    assert_eq!(
        sample
            .linear_quantile(probability(numerator, 1 << shift))
            .to_bits(),
        expected.to_bits()
    );

    // Randomized: 53-bit numerators over 2^54 (probabilities below one half)
    // and 2^53, opposite-sign near-cancelling endpoints, against the exact
    // numerator rounded once. Every result is correctly rounded.
    let mut state = 0x6A09_E667_F3BC_C909_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..50_000 {
        let shift = 53 + (next() % 2) as i32;
        let numerator = (next() >> 11) | 1;
        let denominator = 1_u64 << shift;
        if numerator >= denominator {
            continue;
        }
        let complement = denominator - numerator;
        #[expect(clippy::cast_possible_wrap, reason = "53-bit value")]
        let b = ((next() >> 11) | (1 << 52)) as i64;
        let Ok(balance) =
            i64::try_from(i128::from(b) * i128::from(numerator) / i128::from(complement))
        else {
            continue;
        };
        let a = i64::try_from(next() % 7).expect("small") - 3 - balance;
        if a >= b || a.unsigned_abs() >= 1 << 53 {
            continue;
        }
        #[expect(clippy::cast_precision_loss, reason = "below 2^53")]
        let (lower, upper) = (a as f64 * unit, b as f64 * unit);
        let exact = i128::from(a) * i128::from(complement) + i128::from(b) * i128::from(numerator);
        #[expect(
            clippy::cast_precision_loss,
            reason = "one rounding of the exact numerator"
        )]
        let expected = exact as f64 * 2.0_f64.powi(-52 - shift);
        let values = [lower, upper];
        let sample = SortedSample::new(&values).expect("finite sorted");
        let actual = sample.linear_quantile(probability(numerator, denominator));
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "{a} {b} {numerator}/2^{shift}"
        );
    }
}
