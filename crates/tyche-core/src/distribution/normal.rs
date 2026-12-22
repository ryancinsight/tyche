//! The normal distribution, and the standard-normal functions the rest of
//! the crate shares (bootstrap `BCa` intervals, the `t` distribution's
//! limit, discrete quantile starting points).

use eunomia::{FloatElement, NumericElement, RealField};

use super::error::{DistributionError, finite, positive};
use super::kernel::{Dw, exp_scaled, frexp, mul_f64, two_prod, two_sum};
use super::{continuous_via_core, unit};

const FRAC_1_SQRT_2_LO: f64 = -4.833_646_656_726_457e-17;
const SQRT_2_LO: f64 = -9.667_293_313_452_913e-17;
/// `1 / sqrt(2 pi)`, rounded.
const FRAC_1_SQRT_TAU: f64 = 0.398_942_280_401_432_7;
const LN_SQRT_TAU: Dw = Dw {
    hi: 0.918_938_533_204_672_8,
    lo: -3.878_294_158_067_241_4e-17,
};

/// `u = z / sqrt 2` as a double word.
#[inline]
fn halve_root(z: Dw) -> Dw {
    let p = two_prod(z.hi, core::f64::consts::FRAC_1_SQRT_2);
    let tail = p.lo + z.hi * FRAC_1_SQRT_2_LO + z.lo * core::f64::consts::FRAC_1_SQRT_2;
    let hi = p.hi + tail;
    Dw {
        hi,
        lo: (p.hi - hi) + tail,
    }
}

/// Standard-normal upper tail `Q(z) = P(Z > z)` for finite `z >= 0`,
/// times `2^k`.
///
/// `Q(z) = erfc(u) / 2` with `u = z / sqrt 2` a double word, written as
/// `exp(-u_hi^2) (erfcx(u_hi) - 2 u_lo / sqrt(pi)) / 2`: `erfcx` keeps the
/// relative accuracy where `erfc` underflows or its argument's rounding is
/// amplified (`u^2` times), the square is exact, and the low word enters
/// through `erfc'(u) = -2 e^(-u^2) / sqrt(pi)`.
fn upper_tail_scaled(z: Dw, k: i32) -> f64 {
    let u = halve_root(z);
    let g = <f64 as FloatElement>::erfcx(u.hi) - core::f64::consts::FRAC_2_SQRT_PI * u.lo;
    if g.is_nan() || g <= 0.0 {
        return 0.0;
    }
    let square = two_prod(u.hi, u.hi);
    exp_scaled(square.neg(), g, k - 1)
}

/// Standard-normal `Phi(z)` for a double-word `z`.
pub(crate) fn standard_cdf(z: Dw) -> f64 {
    if z.hi.is_nan() {
        f64::NAN
    } else if z.hi == f64::NEG_INFINITY {
        0.0
    } else if z.hi == f64::INFINITY {
        1.0
    } else if z.hi < 0.0 {
        upper_tail_scaled(z.neg(), 0)
    } else {
        1.0 - upper_tail_scaled(z, 0)
    }
}

/// Standard-normal density `phi(z) multiplier 2^k`, for a double word `z`
/// and a positive normal `multiplier` near 1.
pub(crate) fn standard_density_scaled(z: Dw, multiplier: f64, k: i32) -> f64 {
    if z.hi.is_nan() {
        return f64::NAN;
    }
    if z.hi.is_infinite() {
        return 0.0;
    }
    let square = two_prod(z.hi, z.hi);
    let half = Dw {
        hi: -0.5 * square.hi,
        lo: -0.5 * (square.lo + 2.0 * z.hi * z.lo),
    };
    exp_scaled(half, multiplier * FRAC_1_SQRT_TAU, k)
}

/// `ln phi(z)` as a double word.
pub(crate) fn standard_ln_density(z: Dw) -> Dw {
    let square = two_prod(z.hi, z.hi);
    let half = Dw {
        hi: -0.5 * square.hi,
        lo: -0.5 * (square.lo + 2.0 * z.hi * z.lo),
    };
    super::kernel::add(half, LN_SQRT_TAU.neg())
}

/// Standard-normal quantile `Phi^-1(p)` as a double word, for `p` in
/// `[0, 1]`: `-sqrt 2 erfc^-1(2 p)` for `p <= 1/2`, and
/// `sqrt 2 erfc^-1(2 (1 - p))` above (`1 - p` exact there), so both tails
/// keep their relative accuracy down to the least subnormal `p`.
pub(crate) fn standard_quantile(p: f64) -> Dw {
    let (tail, sign) = if p <= 0.5 { (p, -1.0) } else { (1.0 - p, 1.0) };
    let w = <f64 as FloatElement>::erfc_inv(2.0 * tail);
    if w == 0.0 {
        return Dw::exact(0.0);
    }
    if w.is_infinite() {
        return Dw::exact(sign * f64::INFINITY);
    }
    let p = two_prod(w, core::f64::consts::SQRT_2);
    let tail = p.lo + w * SQRT_2_LO;
    let hi = p.hi + tail;
    let lo = (p.hi - hi) + tail;
    Dw {
        hi: sign * hi,
        lo: sign * lo,
    }
}

/// `Phi(z)` for binary64 `z`: the bootstrap `BCa` adjustment's CDF.
#[must_use]
pub(crate) fn standard_normal_cdf(z: f64) -> f64 {
    standard_cdf(Dw::exact(z))
}

/// `Phi^-1(p)` for `p` in the open unit interval (NaN outside): the
/// bootstrap `BCa` adjustment's quantile, odd in `p - 1/2` and zero at one
/// half.
#[must_use]
pub(crate) fn standard_normal_quantile(probability: f64) -> f64 {
    if !(0.0 < probability && probability < 1.0) {
        return f64::NAN;
    }
    standard_quantile(probability).hi
}

/// Binary64 core of [`Normal`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NormalCore {
    location: f64,
    scale: f64,
    /// `scale = scale_mantissa 2^scale_exponent`, mantissa in `[0.5, 1)`.
    scale_mantissa: f64,
    scale_exponent: i32,
}

impl NormalCore {
    pub(crate) fn new(location: f64, scale: f64) -> Self {
        let (scale_mantissa, scale_exponent) = frexp(scale);
        Self {
            location,
            scale,
            scale_mantissa,
            scale_exponent,
        }
    }

    /// `(x - mu) / sigma` as a double word.
    fn standardize(&self, x: f64) -> Dw {
        standardize(x, self.location, self.scale)
    }

    pub(crate) fn pdf(&self, x: f64) -> f64 {
        standard_density_scaled(
            self.standardize(x),
            1.0 / self.scale_mantissa,
            -self.scale_exponent,
        )
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            return f64::NAN;
        }
        if x.is_infinite() {
            return f64::NEG_INFINITY;
        }
        let sum = super::kernel::add(
            standard_ln_density(self.standardize(x)),
            super::kernel::ln_dw(self.scale).neg(),
        );
        sum.hi + sum.lo
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        standard_cdf(self.standardize(x))
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        standard_cdf(self.standardize(x).neg())
    }

    /// `mu + sigma z` rounded once from a double-word `z`.
    fn unstandardize(&self, z: Dw) -> f64 {
        if z.hi.is_infinite() {
            return z.hi;
        }
        let product = mul_f64(z, self.scale);
        if !product.hi.is_finite() {
            return product.hi;
        }
        let sum = two_sum(self.location, product.hi);
        sum.hi + (sum.lo + product.lo)
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| self.unstandardize(standard_quantile(p)))
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| self.unstandardize(standard_quantile(q).neg()))
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn mean(&self) -> Option<f64> {
        Some(self.location)
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn variance(&self) -> Option<f64> {
        Some(self.scale * self.scale)
    }
}

/// `(x - location) / scale` as a double word, for finite positive `scale`;
/// infinite `x` gives an infinite word of its sign.
pub(crate) fn standardize(x: f64, location: f64, scale: f64) -> Dw {
    if !x.is_finite() {
        return Dw::exact(x);
    }
    let difference = two_sum(x, -location);
    if !difference.hi.is_finite() {
        // `x - location` overflows: halve both (exact here, the values are
        // huge) and the scale.
        let half = two_sum(0.5 * x, -0.5 * location);
        return super::kernel::div(half, Dw::exact(0.5 * scale));
    }
    super::kernel::div(difference, Dw::exact(scale))
}

/// Normal distribution with location `mu` and scale `sigma`.
///
/// Distribution function `Phi((x - mu) / sigma)` through Eunomia's `erfcx`,
/// with the standardized argument kept as a double word; quantiles through
/// `erfc_inv`, with `mu + sigma z` rounded once.
///
/// ```
/// use tyche_core::{ContinuousDistribution, Normal};
///
/// let normal = Normal::new(0.0_f64, 1.0).unwrap();
/// assert_eq!(normal.cdf(0.0), 0.5);
/// let tail = normal.sf(10.0);
/// assert!((tail / 7.619_853_024_160_527e-24 - 1.0).abs() < 1e-15);
/// assert!((normal.quantile(0.975) - 1.959_963_984_540_054).abs() < 1e-15);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Normal<T> {
    location: T,
    scale: T,
    core: NormalCore,
}

impl<T: RealField> Normal<T> {
    /// Normal distribution with mean `location` and standard deviation
    /// `scale`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite parameter, and
    /// [`DistributionError::NotPositive`] for `scale <= 0`.
    pub fn new(location: T, scale: T) -> Result<Self, DistributionError> {
        let mu = finite(location.to_f64(), "location")?;
        let sigma = positive(scale.to_f64(), "scale")?;
        Ok(Self {
            location,
            scale,
            core: NormalCore::new(mu, sigma),
        })
    }

    /// The standard normal distribution.
    #[must_use]
    pub fn standard() -> Self {
        Self {
            location: <T as NumericElement>::ZERO,
            scale: <T as NumericElement>::ONE,
            core: NormalCore::new(0.0, 1.0),
        }
    }

    /// Location (mean) `mu`.
    #[must_use]
    pub fn location(&self) -> T {
        self.location
    }

    /// Scale (standard deviation) `sigma`.
    #[must_use]
    pub fn scale(&self) -> T {
        self.scale
    }
}

continuous_via_core!(Normal);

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
