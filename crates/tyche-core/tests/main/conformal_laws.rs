//! Conformal-rank evidence.

use tyche_core::{ConformalCalibrator, ConformalQuantile};

fn corrected_rank_selects_upper_tail<T: eunomia::RealField>() {
    let calibrator = ConformalCalibrator::new(T::from_f64(0.1)).expect("valid");
    let mut scores = [
        T::from_f64(0.5),
        T::from_f64(0.1),
        T::from_f64(0.3),
        T::from_f64(0.2),
        T::from_f64(0.4),
    ];
    assert_eq!(
        calibrator.calibrate_in_place(&mut scores).expect("valid"),
        T::from_f64(0.5)
    );
    assert_eq!(
        scores,
        [
            T::from_f64(0.1),
            T::from_f64(0.2),
            T::from_f64(0.3),
            T::from_f64(0.4),
            T::from_f64(0.5),
        ]
    );
}

#[test]
fn corrected_rank_is_native_for_every_supported_primitive_field() {
    corrected_rank_selects_upper_tail::<f32>();
    corrected_rank_selects_upper_tail::<f64>();
}

#[test]
fn sorted_calibration_borrows_without_mutation() {
    let calibrator = ConformalCalibrator::new(0.1_f32).expect("valid");
    let scores = [0.1_f32, 0.2, 0.3, 0.4, 0.5];
    let before = scores.map(f32::to_bits);
    assert_eq!(
        calibrator
            .calibrate_sorted(&scores)
            .expect("valid")
            .to_bits(),
        0.5_f32.to_bits()
    );
    assert_eq!(scores.map(f32::to_bits), before);
}

#[test]
fn sorted_calibration_rejects_decreasing_scores() {
    let calibrator = ConformalCalibrator::new(0.1_f64).expect("valid");
    let scores = [0.1_f64, 0.3, 0.2];
    assert_eq!(
        calibrator.calibrate_sorted(&scores),
        Err(tyche_core::ConformalError::InvalidScore {
            index: 2,
            value: 0.2,
        })
    );
}

#[test]
fn invalid_scores_are_rejected_before_sorting() {
    let calibrator = ConformalCalibrator::new(0.05_f64).expect("valid");
    let mut scores = [0.2, f64::NAN, 0.1];
    let before = scores.map(f64::to_bits);
    assert!(calibrator.calibrate_in_place(&mut scores).is_err());
    assert_eq!(scores.map(f64::to_bits), before);
}

#[test]
fn quantile_is_unbounded_when_the_corrected_rank_exceeds_n() {
    // #217: n = 5, alpha = 0.1, k = ceil(6 · 0.9) = 6 > 5.
    let calibrator = ConformalCalibrator::new(0.1_f64).expect("valid");
    let mut scores = [0.5, 0.1, 0.3, 0.2, 0.4];
    assert_eq!(
        calibrator.quantile_in_place(&mut scores),
        Ok(ConformalQuantile::Unbounded)
    );
    assert_eq!(
        calibrator.quantile_sorted(&scores),
        Ok(ConformalQuantile::Unbounded)
    );
    assert!(
        calibrator
            .quantile_sorted(&scores)
            .expect("valid")
            .radius()
            .is_infinite()
    );
    // The 0.7 capped form keeps its value.
    assert_eq!(calibrator.calibrate_sorted(&scores), Ok(0.5));
    // Exactly at k = n the largest score is the finite quantile: n = 9.
    let nine = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];
    assert_eq!(
        calibrator.quantile_sorted(&nine),
        Ok(ConformalQuantile::Finite(0.9))
    );
}

#[test]
fn binary32_rank_is_exact() {
    // #217: alpha = 0.4f32, n = 24, exact k = ceil(25 · (1 - alpha)) = 15;
    // binary32 rank arithmetic gave 16.
    let calibrator = ConformalCalibrator::new(0.4_f32).expect("valid");
    #[expect(clippy::cast_precision_loss, reason = "small integers")]
    let scores: [f32; 24] = core::array::from_fn(|index| (index + 1) as f32);
    assert_eq!(
        calibrator.quantile_sorted(&scores),
        Ok(ConformalQuantile::Finite(15.0))
    );
    // The 0.7 capped form keeps its binary32 rank arithmetic (16).
    assert_eq!(calibrator.calibrate_sorted(&scores), Ok(16.0));
    // Randomized binary32 alphas against an exact rational rank.
    let mut state = 0x243F_6A88_85A3_08D3_u64;
    for _ in 0..4_000 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let len = usize::try_from(1 + state % 5_000).expect("small");
        #[expect(clippy::cast_precision_loss, reason = "24-bit fraction")]
        let alpha32 = ((state >> 40) | 1) as f32 / 16_777_216.0;
        let alpha = f64::from(alpha32);
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "alpha is an exact multiple of 2^-24"
        )]
        let numerator = (alpha * 16_777_216.0) as u128;
        let shift = 24;
        let count = len as u128 + 1;
        let exact = count - ((count * numerator) >> shift);
        let rank = usize::try_from(exact).expect("small");
        let calibrator = ConformalCalibrator::new(alpha32).expect("valid");
        let expected = if rank > len {
            ConformalQuantile::Unbounded
        } else {
            #[expect(clippy::cast_precision_loss, reason = "small integers")]
            ConformalQuantile::Finite(rank as f32)
        };
        #[expect(clippy::cast_precision_loss, reason = "small integers")]
        let sorted: Vec<f32> = (1..=len).map(|index| index as f32).collect();
        assert_eq!(calibrator.quantile_sorted(&sorted), Ok(expected));
    }
}

#[test]
fn binary64_rank_is_the_ceiling_of_the_exact_product() {
    // Independent of the implementation's `(n+1) - floor((n+1)·alpha)`:
    // alpha = k/2^40 exactly, and k = ceil((n+1)(2^40 - k_alpha) / 2^40).
    let mut state = 0xB7E1_5162_8AED_2A6B_u64;
    for _ in 0..4_000 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let len = usize::try_from(1 + state % 3_000).expect("small");
        let numerator = 1 + (state >> 24) % ((1 << 40) - 1);
        #[expect(clippy::cast_precision_loss, reason = "40-bit numerator")]
        let alpha = numerator as f64 / (1_u64 << 40) as f64;
        let count = len as u128 + 1;
        let rank = (count * u128::from((1_u64 << 40) - numerator)).div_ceil(1 << 40);
        let rank = usize::try_from(rank).expect("small");
        #[expect(clippy::cast_precision_loss, reason = "small integers")]
        let sorted: Vec<f64> = (1..=len).map(|index| index as f64).collect();
        let expected = if rank > len {
            ConformalQuantile::Unbounded
        } else {
            #[expect(clippy::cast_precision_loss, reason = "small integers")]
            ConformalQuantile::Finite(rank as f64)
        };
        let calibrator = ConformalCalibrator::new(alpha).expect("valid");
        assert_eq!(calibrator.quantile_sorted(&sorted), Ok(expected));
        let wrapped = ConformalCalibrator::new(eunomia::F64(alpha)).expect("valid");
        let wrapped_sorted: Vec<eunomia::F64> = sorted.iter().map(|&v| eunomia::F64(v)).collect();
        let wrapped_radius = wrapped
            .quantile_sorted(&wrapped_sorted)
            .expect("valid")
            .radius();
        let native_radius = calibrator.quantile_sorted(&sorted).expect("valid").radius();
        assert_eq!(wrapped_radius.0.to_bits(), native_radius.to_bits());
    }
    // Decimal 0.3 is stored slightly low: rank 8 of 9, one more conservative
    // than the decimal arithmetic of the 0.7 capped form (rank 7).
    let nine: Vec<f64> = (1..=9).map(f64::from).collect();
    let calibrator = ConformalCalibrator::new(0.3_f64).expect("valid");
    assert_eq!(
        calibrator.quantile_sorted(&nine),
        Ok(ConformalQuantile::Finite(8.0))
    );
    assert_eq!(calibrator.calibrate_sorted(&nine), Ok(7.0));
}
