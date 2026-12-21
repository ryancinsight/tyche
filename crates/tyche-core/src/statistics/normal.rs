//! Standard-normal distribution and quantile functions in binary64.
//!
//! The cumulative distribution uses Eunomia's complementary error function.
//! The quantile uses Wichura's algorithm AS 241 (`PPND16`, Applied Statistics
//! 37(3), 1988), accurate to about one part in 10^16, and in the tails
//! (`|p - 1/2| > 0.425`) one Halley step against the same CDF, so the
//! quantile and the CDF used for `BCa` adjustments agree to rounding.

#![expect(
    clippy::excessive_precision,
    reason = "AS 241 coefficients are kept exactly as published"
)]

use core::f64::consts::FRAC_1_SQRT_2;

use eunomia::{FloatElement, NumericElement};

/// `sqrt(2 * pi)`.
const SQRT_TAU: f64 = 2.506_628_274_631_000_5;

/// Standard-normal cumulative distribution `Phi(z)`.
///
/// `0.5 * erfc(-z / sqrt 2)`; the lower tail never subtracts from one.
#[must_use]
pub(crate) fn standard_normal_cdf(z: f64) -> f64 {
    0.5 * <f64 as FloatElement>::erfc(-z * FRAC_1_SQRT_2)
}

/// Standard-normal quantile `Phi^-1(p)` for `p` in the open unit interval.
///
/// Returns NaN outside `(0, 1)` and exactly zero at one half. The result is
/// odd in `p - 1/2`: the upper half solves the lower tail `1 - p`, which is
/// exact for `p >= 1/2`.
#[must_use]
pub(crate) fn standard_normal_quantile(probability: f64) -> f64 {
    if !(0.0 < probability && probability < 1.0) {
        return f64::NAN;
    }
    let centered = probability - 0.5;
    if centered.abs() <= 0.425 {
        return central(centered);
    }
    let tail = if centered < 0.0 {
        probability
    } else {
        1.0 - probability
    };
    let magnitude = refine_lower_tail(tail_quantile(tail), tail);
    if centered < 0.0 {
        magnitude
    } else {
        -magnitude
    }
}

// Coefficients of Wichura's AS 241, highest degree first.
const CENTRAL_NUMERATOR: [f64; 8] = [
    2_509.080_928_730_122_7,
    33_430.575_583_588_128,
    67_265.770_927_008_700,
    45_921.953_931_549_871,
    13_731.693_765_509_461,
    1_971.590_950_306_551_4,
    133.141_667_891_784_38,
    3.387_132_872_796_366_6,
];
const CENTRAL_DENOMINATOR: [f64; 8] = [
    5_226.495_278_852_545_9,
    28_729.085_735_721_943,
    39_307.895_800_092_711,
    21_213.794_301_586_596,
    5_394.196_021_424_751_1,
    687.187_007_492_057_91,
    42.313_330_701_600_911,
    1.0,
];
const NEAR_NUMERATOR: [f64; 8] = [
    7.745_450_142_783_414_1e-4,
    0.022_723_844_989_269_185,
    0.241_780_725_177_450_61,
    1.270_458_252_452_368_4,
    3.647_848_324_763_204_6,
    5.769_497_221_460_691_4,
    4.630_337_846_156_545_3,
    1.423_437_110_749_683_6,
];
const NEAR_DENOMINATOR: [f64; 8] = [
    1.050_750_071_644_416_8e-9,
    5.475_938_084_995_345e-4,
    0.015_198_666_563_616_457,
    0.148_103_976_427_480_07,
    0.689_767_334_985_100_0,
    1.676_384_830_183_803_8,
    2.053_191_626_637_758_8,
    1.0,
];
const FAR_NUMERATOR: [f64; 8] = [
    2.010_334_399_292_288_1e-7,
    2.711_555_568_743_487_6e-5,
    0.001_242_660_947_388_078_4,
    0.026_532_189_526_576_123,
    0.296_560_571_828_504_89,
    1.784_826_539_917_291_3,
    5.463_784_911_164_114_4,
    6.657_904_643_501_103_8,
];
const FAR_DENOMINATOR: [f64; 8] = [
    2.044_263_103_389_939_8e-15,
    1.421_511_758_316_445_9e-7,
    1.846_318_317_510_054_7e-5,
    7.868_691_311_456_132_6e-4,
    0.014_875_361_290_850_615,
    0.136_929_880_922_735_81,
    0.599_832_206_555_887_94,
    1.0,
];

#[inline]
fn horner(coefficients: &[f64; 8], r: f64) -> f64 {
    coefficients[1..]
        .iter()
        .fold(coefficients[0], |value, &coefficient| {
            value * r + coefficient
        })
}

// AS 241 central region, |p - 1/2| <= 0.425.
fn central(q: f64) -> f64 {
    let r = 0.180_625 - q * q;
    q * horner(&CENTRAL_NUMERATOR, r) / horner(&CENTRAL_DENOMINATOR, r)
}

// AS 241 tail regions for the lower tail probability `tail` < 0.075;
// returns a negative quantile.
fn tail_quantile(tail: f64) -> f64 {
    let r = <f64 as NumericElement>::sqrt(-<f64 as FloatElement>::ln(tail));
    let value = if r <= 5.0 {
        let r = r - 1.6;
        horner(&NEAR_NUMERATOR, r) / horner(&NEAR_DENOMINATOR, r)
    } else {
        let r = r - 5.0;
        horner(&FAR_NUMERATOR, r) / horner(&FAR_DENOMINATOR, r)
    };
    -value
}

// One Halley step on Phi(z) = tail for z <= -1.13. The density stays a
// normal binary64 number while z^2 / 2 < 708; beyond that AS 241 stands.
fn refine_lower_tail(z: f64, tail: f64) -> f64 {
    let half_square = 0.5 * z * z;
    if half_square >= 708.0 {
        return z;
    }
    let residual = standard_normal_cdf(z) - tail;
    let step = residual * SQRT_TAU * <f64 as FloatElement>::exp(half_square);
    z - step / (1.0 + 0.5 * z * step)
}

#[cfg(test)]
mod tests {
    use super::{standard_normal_cdf, standard_normal_quantile};

    // (p, Phi^-1(p)) as binary64 bits; Phi^-1 correctly rounded from a
    // 200-bit mpmath 1.4.1 root of erfc(-x / sqrt 2) / 2 = p. Uniform p,
    // log-uniform tails down to 1e-307, the subnormal minimum and the
    // AS 241 region boundaries.
    const REFERENCE: [(u64, u64); 49] = [
        (0x3fd4_b9ad_0f95_3a6e, 0xbfdd_3f9d_1d7c_bd8b),
        (0x3fc3_4f06_9651_3270, 0xbff0_8657_66e0_6dc1),
        (0x3fe4_d474_8831_71ff, 0x3fd8_d272_10f2_13f1),
        (0x3fb2_8b2f_3a47_e100, 0xbff7_537d_f7ef_6e20),
        (0x3fe1_25f2_0460_63a0, 0x3fb7_0e76_e54f_d389),
        (0x3fd7_6772_7ca9_8cc2, 0xbfd5_f884_636a_bb39),
        (0x3fad_b208_fa38_9760, 0xbff9_2613_a718_8384),
        (0x3fe0_3ce9_dcdb_d9d7, 0x3f93_1648_fb65_817b),
        (0x3fa3_32a1_8580_28d0, 0xbffc_7cff_dc5b_6ad9),
        (0x3fdb_c0d9_d358_6aa4, 0xbfc5_6388_6201_2eb2),
        (0x3fb1_e20b_87b3_82e0, 0xbff7_a141_0857_46a4),
        (0x3fb7_38f7_d1a2_2dd8, 0xbff5_61cd_0542_e26c),
        (0x3b54_20b8_a53f_3a4f, 0xc023_90e6_29ae_f969),
        (0x10af_b777_149c_d820, 0xc040_1e6d_7006_6d1d),
        (0x2f91_2856_1614_855c, 0xc032_d9ce_5926_f728),
        (0x3571_7657_90b7_6401, 0xc02e_07ce_f7e5_2e49),
        (0x3a73_f597_2000_f47a, 0xc025_7172_cfbc_7eae),
        (0x0a4b_89e7_c4c1_3648, 0xc041_2e7c_4999_472e),
        (0x086f_9e62_ac21_5569, 0xc041_7ab4_411f_c448),
        (0x1528_7149_d160_2eab, 0xc03e_a923_4abd_36e3),
        (0x2de3_76d9_2bf5_7a82, 0xc033_cf55_0598_7dff),
        (0x306a_719f_f383_6566, 0xc032_582f_ec38_6b7e),
        (0x2d2f_0690_1f23_05a3, 0xc034_338d_e144_6831),
        (0x2297_38b6_0fe6_ca39, 0xc039_5904_4f93_b2a4),
        (0x0000_0000_0000_0001, 0xc043_3bd3_f27f_cd03),
        (0x0000_1268_8b70_e62b, 0xc042_d4df_2934_7fc2),
        (0x0010_0000_0000_0000, 0xc042_c27b_05bf_1a0b),
        (0x3fb3_3333_3333_3333, 0xbff7_0852_26d3_e524),
        (0x3fb3_3331_85b4_0987, 0xbff7_0852_e475_e819),
        (0x3fed_9999_9999_999a, 0x3ff7_0852_26d3_e525),
        (0x3fe0_0000_0000_232f, 0x3d86_0c4c_db0c_2c37),
        (0x3fdf_ffff_ffff_b9a2, 0xbd86_0c4c_db0c_2c37),
        (0x01a5_6e1f_c2f8_f359, 0xc042_8607_4064_c26e),
        (0x3f99_9999_9999_999a, 0xbfff_5c03_31ee_ff85),
        (0x3fef_3333_3333_3333, 0x3fff_5c03_31ee_ff83),
        (0x3fef_ffff_ffff_ffff, 0x4020_6b48_528c_ea52),
        (0x3fef_ffff_ffff_ffff, 0x4020_6b48_528c_ea52),
        (0x3fed_1edc_16f5_ae20, 0x3ff5_7429_b152_59cf),
        (0x0628_7469_2f46_a432, 0xc041_d601_5dcc_4cdb),
        (0x26d3_b3cc_1005_2d77, 0xc037_6cc4_d6c3_fdd3),
        (0x3fd7_4562_8ce8_ef14, 0xbfd6_532a_d6ba_538f),
        (0x3fe7_7564_fe05_ca28, 0x3fe3_e8b3_e5b3_8a61),
        (0x1020_ac40_20e6_4cc0, 0xc040_36e6_e30c_7bc7),
        (0x2eef_066f_52a1_4913, 0xc033_381f_905d_b515),
        (0x3dc6_c77b_d9f1_d7a1, 0xc019_fb2e_d8e5_d2f7),
        (0x01b3_bbee_c7ea_3652, 0xc042_83eb_5dc4_7695),
        (0x3fee_3ad3_d914_6af6, 0x3ff9_867b_cd64_c22c),
        (0x257e_9606_7971_e7d6, 0xc038_0c35_8e83_3454),
        (0x3fea_7592_9643_064b, 0x3fee_2336_dd49_edc4),
    ];

    #[test]
    fn quantile_is_within_four_ulps_of_a_high_precision_reference() {
        for (probability, expected) in REFERENCE {
            let probability = f64::from_bits(probability);
            let actual = standard_normal_quantile(probability);
            let ulps = actual.to_bits().abs_diff(expected);
            assert!(ulps <= 4, "p={probability:e}: {actual:e}, {ulps} ulps");
        }
    }

    #[test]
    fn quantile_edges_and_symmetry() {
        assert_eq!(standard_normal_quantile(0.5).to_bits(), 0);
        for p in [0.0, 1.0, -0.1, 1.1, f64::NAN] {
            assert!(standard_normal_quantile(p).is_nan());
        }
        for p in [1e-10, 0.01, 0.075, 0.2, 0.4999] {
            assert_eq!(
                standard_normal_quantile(1.0 - p).to_bits(),
                (-standard_normal_quantile(1.0 - (1.0 - p))).to_bits()
            );
        }
        let smallest = standard_normal_quantile(f64::from_bits(1));
        assert!(smallest.is_finite() && smallest < -38.0);
    }

    #[test]
    fn quantile_inverts_the_cdf_in_the_tails() {
        for exponent in 2..=300 {
            let tail = 10_f64.powi(-exponent);
            let z = standard_normal_quantile(tail);
            let back = standard_normal_cdf(z);
            // d ln Phi / dz is about |z|, so a few ulps in z move Phi by
            // about z^2 ulps relative.
            let bound = 8.0 * f64::EPSILON * (z * z + 1.0) * tail;
            assert!((back - tail).abs() <= bound, "{tail:e}: {back:e}");
        }
    }
}
