//! Beta, Student `t`, Fisher `F`, Bernoulli and binomial distributions,
//! through Eunomia's regularized incomplete beta functions, their inverses
//! and the beta density `x^(a-1) (1-x)^(b-1) / B(a, b)`
//! (`ibeta_derivative`).

#![expect(
    clippy::float_cmp,
    reason = "exact comparisons with support endpoints and the probabilities 0, 1/2 and 1 are intended"
)]

use eunomia::{FloatElement, NumericElement, RealField};

use super::error::{DistributionError, probability, shape_parameter, wide_enough};
use super::gamma::{cornish_fisher, guess, successor};
use super::kernel::{
    Dw, add, add_f64, div, exp_scaled, frexp, is_normal_positive, ln_2_times, ln_dw, mul, mul_f64,
    scale2, scaled_product, smallest_holding, two_prod, two_sum,
};
use super::normal::{
    standard_cdf, standard_density_scaled, standard_ln_density, standard_quantile,
};
use super::{continuous_via_core, discrete_via_core, unit};

#[inline]
fn ibeta(a: f64, b: f64, x: f64) -> f64 {
    <f64 as FloatElement>::ibeta(a, b, x)
}

#[inline]
fn ibetac(a: f64, b: f64, x: f64) -> f64 {
    <f64 as FloatElement>::ibetac(a, b, x)
}

#[inline]
fn density(a: f64, b: f64, x: f64) -> f64 {
    <f64 as FloatElement>::ibeta_derivative(a, b, x)
}

#[inline]
fn ln_density(a: f64, b: f64, x: f64) -> f64 {
    <f64 as FloatElement>::ln_ibeta_derivative(a, b, x)
}

#[inline]
fn ln(x: f64) -> f64 {
    <f64 as FloatElement>::ln(x)
}

#[inline]
fn sqrt(x: f64) -> f64 {
    <f64 as NumericElement>::sqrt(x)
}

#[inline]
fn exp(x: f64) -> f64 {
    <f64 as FloatElement>::exp(x)
}

/// A density's factors multiplied without intermediate overflow or
/// underflow, where the beta density `g` is a normal binary64 number (so it
/// carries full precision) and the other factors are positive and finite;
/// `None` otherwise, where the logarithm must be used.
fn density_product(g: f64, factors: &[f64]) -> Option<f64> {
    if !is_normal_positive(g) || !factors.iter().all(|f| *f > 0.0 && f.is_finite()) {
        return None;
    }
    let mut all = [g; 6];
    all[1..=factors.len()].copy_from_slice(factors);
    Some(scaled_product(&all[..=factors.len()]))
}

/// Binary64 core of [`Beta`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BetaCore {
    a: f64,
    b: f64,
}

impl BetaCore {
    pub(crate) fn pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if !(0.0..=1.0).contains(&x) {
            0.0
        } else {
            density(self.a, self.b, x)
        }
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if !(0.0..=1.0).contains(&x) {
            f64::NEG_INFINITY
        } else {
            ln_density(self.a, self.b, x)
        }
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x <= 0.0 {
            0.0
        } else if x >= 1.0 {
            1.0
        } else {
            ibeta(self.a, self.b, x)
        }
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x <= 0.0 {
            1.0
        } else if x >= 1.0 {
            0.0
        } else {
            ibetac(self.a, self.b, x)
        }
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| match p {
            0.0 => 0.0,
            1.0 => 1.0,
            _ => <f64 as FloatElement>::ibeta_inv(self.a, self.b, p),
        })
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| match q {
            0.0 => 1.0,
            1.0 => 0.0,
            _ => <f64 as FloatElement>::ibetac_inv(self.a, self.b, q),
        })
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn mean(&self) -> Option<f64> {
        Some(1.0 / (1.0 + self.b / self.a))
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn variance(&self) -> Option<f64> {
        let mean = 1.0 / (1.0 + self.b / self.a);
        let complement = 1.0 / (1.0 + self.a / self.b);
        Some(mean * complement / (self.a + self.b + 1.0))
    }
}

/// Beta distribution with shape parameters `alpha` and `beta` on `[0, 1]`.
///
/// ```
/// use tyche_core::{Beta, ContinuousDistribution};
///
/// let beta = Beta::new(2.0_f64, 5.0).unwrap();
/// // I_x(2, 5) = 1 - (1 - x)^5 (1 + 5x).
/// let expected = 1.0 - 0.5_f64.powi(5) * 3.5;
/// assert!((beta.cdf(0.5) - expected).abs() < 1e-16);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beta<T> {
    shape_a: T,
    shape_b: T,
    core: BetaCore,
}

impl<T: RealField> Beta<T> {
    /// Beta distribution with shape parameters `alpha` and `beta`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite parameter,
    /// [`DistributionError::NotPositive`] for a parameter `<= 0`, and
    /// [`DistributionError::Subnormal`] for a shape parameter below the
    /// normal range.
    pub fn new(alpha: T, beta: T) -> Result<Self, DistributionError> {
        let a = shape_parameter(alpha.to_f64(), "alpha")?;
        let b = shape_parameter(beta.to_f64(), "beta")?;
        Ok(Self {
            shape_a: alpha,
            shape_b: beta,
            core: BetaCore { a, b },
        })
    }

    /// First shape parameter `alpha`.
    #[must_use]
    pub fn alpha(&self) -> T {
        self.shape_a
    }

    /// Second shape parameter `beta`.
    #[must_use]
    pub fn beta(&self) -> T {
        self.shape_b
    }
}

continuous_via_core!(Beta);

/// Degrees of freedom from which a `t` distribution is evaluated as the
/// standard normal: `2^80`. Between `|t| <= 38.5`, where the normal tail is
/// still representable, they differ by at most `t^4 / (4 nu) < 2^-63`
/// relative.
const NORMAL_LIMIT: f64 = 1_208_925_819_614_629_174_706_176.0;

/// `2^-200`: below it, `z = t^2 / (nu + t^2)` no longer changes the `t`
/// density (`(1 - z)^((nu + 1) / 2) = 1` to rounding for `nu < 2^80`).
const TINY_Z: f64 = 6.223_015_277_861_142e-61;

/// `1e-289` (about `2^-960`): below it `x = nu / (nu + t^2)` is no longer
/// carried to full precision (or underflows), and the far tail and density
/// come from the leading terms in `x`, in logarithms as double words.
const TINY_X: f64 = 1.0e-289;

/// `ln TINY_X`, rounded down.
const TINY_LN_X: f64 = -665.4;

/// `t^2 / (nu + t^2)` and `nu / (nu + t^2)` as double words.
#[derive(Clone, Copy)]
struct Split {
    /// `x = nu / (nu + t^2)`.
    x: Dw,
    /// `z = t^2 / (nu + t^2) = 1 - x`.
    z: Dw,
    /// `t^2 >= nu`, so `x <= 1/2`.
    far: bool,
}

/// Binary64 core of [`StudentT`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct StudentCore {
    nu: f64,
    half: f64,
    /// `P(|T| > sqrt(nu)) = I_(1/2)(nu/2, 1/2)`.
    boundary: f64,
    /// Density at `t = 0`.
    peak: f64,
    ln_sqrt_nu: f64,
    sqrt_nu: f64,
    /// `ln nu` as a double word.
    ln_nu: Dw,
    /// `ln(a B(a, 1/2)) = ln(a + 1/2) + ln B(a + 1, 1/2)`, `a = nu/2`: the
    /// far tail is `P(|T| > t) = x^a / (a B(a, 1/2))` to leading order.
    ln_tail_constant: f64,
    /// `ln(1 / (sqrt(nu) B(a, 1/2))) = ln nu / 2 - ln 2 - ln(a + 1/2) -
    /// ln B(a + 1, 1/2)`: the density is `x^((nu + 1)/2)` times this.
    ln_density_constant: Dw,
    normal: bool,
}

impl StudentCore {
    fn new(nu: f64) -> Self {
        let half = 0.5 * nu;
        let sqrt_nu = sqrt(nu);
        // f(0) = 1 / (sqrt(nu) B(1/2, nu/2)) from the density of
        // z ~ Beta(1/2, nu/2) at z0 = 2^-200: f(0) = g(z0) sqrt(z0) / sqrt(nu),
        // with (1 - z0)^(3/2) and (1 - z0)^((nu+1)/2) equal to 1 to rounding.
        let peak = density(0.5, half, TINY_Z) * sqrt(TINY_Z) / sqrt_nu;
        let ln_nu = ln_dw(nu);
        // B(a, 1/2) = B(a + 1, 1/2) (a + 1/2) / a, so neither constant
        // carries ln B(a, 1/2) ~ -ln a, which is large for small nu.
        let ln_shifted = ln(half + 0.5) + <f64 as FloatElement>::ln_beta(half + 1.0, 0.5);
        Self {
            nu,
            half,
            boundary: ibeta(half, 0.5, 0.5),
            peak,
            ln_sqrt_nu: 0.5 * ln(nu),
            sqrt_nu,
            ln_nu,
            ln_tail_constant: ln_shifted,
            ln_density_constant: add_f64(add(mul_f64(ln_nu, 0.5), ln_2_times(-1)), -ln_shifted),
            normal: nu >= NORMAL_LIMIT,
        }
    }

    fn split(&self, s: f64) -> Split {
        let square = two_prod(s, s);
        if !square.hi.is_finite() {
            // nu < 2^80 is negligible beside t^2 > MAX.
            let x = div(div(Dw::exact(self.nu), Dw::exact(s)), Dw::exact(s));
            let z = add_f64(x.neg(), 1.0);
            return Split { x, z, far: true };
        }
        let total = add_f64(square, self.nu);
        Split {
            x: div(Dw::exact(self.nu), total),
            z: div(square, total),
            far: square.hi >= self.nu,
        }
    }

    /// `ln x`, `x = nu / (nu + s^2)`, as a double word for the far side.
    fn ln_far_x(&self, s: f64, split: &Split) -> Dw {
        if split.x.hi >= TINY_X {
            add_f64(ln_dw(split.x.hi), split.x.lo / split.x.hi)
        } else {
            // nu / s^2 < 1e-289, so ln x = ln nu - 2 ln s to rounding.
            add(self.ln_nu, mul_f64(ln_dw(s), -2.0))
        }
    }

    /// `ln f(s)` on the far side as a double word: `((nu + 1)/2) ln x + ln
    /// (1 / (sqrt(nu) B(nu/2, 1/2)))`, exact in form since `1 + t^2/nu =
    /// 1/x`.
    fn ln_far_density(&self, s: f64, split: &Split) -> Dw {
        // (nu + 1) / 2 as a double word: rounding nu + 1 would cost
        // |ln f| 2^-53 relative in the density.
        let exponent = mul_f64(two_sum(self.nu, 1.0), 0.5);
        add(
            mul(self.ln_far_x(s, split), exponent),
            self.ln_density_constant,
        )
    }

    /// `P(|T| > s)` for finite `s >= 0`.
    fn two_sided(&self, s: f64) -> f64 {
        let split = self.split(s);
        if split.far && split.x.hi < TINY_X {
            // I_x(a, 1/2) = x^a / (a B(a, 1/2)) (1 + O(x)).
            let exponent = add_f64(
                mul_f64(self.ln_far_x(s, &split), self.half),
                -self.ln_tail_constant,
            );
            return exp_scaled(exponent, 1.0, 0);
        }
        if split.far {
            let (x, a, b) = (split.x, self.half, 0.5);
            let value = ibeta(a, b, x.hi);
            if x.lo == 0.0 {
                value
            } else {
                value + density(a, b, x.hi) * x.lo
            }
        } else {
            let (z, a, b) = (split.z, 0.5, self.half);
            let value = ibetac(a, b, z.hi);
            if z.lo == 0.0 || z.hi == 0.0 {
                value
            } else {
                value - density(a, b, z.hi) * z.lo
            }
        }
    }

    pub(crate) fn cdf(&self, t: f64) -> f64 {
        if t.is_nan() {
            return f64::NAN;
        }
        if self.normal {
            return standard_cdf(Dw::exact(t));
        }
        if t.is_infinite() {
            return if t > 0.0 { 1.0 } else { 0.0 };
        }
        let tail = 0.5 * self.two_sided(t.abs());
        if t < 0.0 { tail } else { 1.0 - tail }
    }

    pub(crate) fn sf(&self, t: f64) -> f64 {
        self.cdf(-t)
    }

    /// `ln f(t)` for finite `t` (not the normal limit).
    fn ln_density_at(&self, s: f64) -> f64 {
        let split = self.split(s);
        if split.far {
            let value = self.ln_far_density(s, &split);
            value.hi + value.lo
        } else if split.z.hi < TINY_Z {
            ln(self.peak) - 0.5 * (self.nu + 1.0) * split.z.hi
        } else {
            // f = g(z) sqrt(z) (1 - z)^(3/2) / sqrt(nu), g ~ Beta(1/2, nu/2),
            // and ln f has slope -(nu + 1) / (2 (1 - z)) in z.
            let z = split.z;
            let step = -0.5 * (self.nu + 1.0) * (z.lo / split.x.hi);
            ln_density(0.5, self.half, z.hi) + 0.5 * ln(z.hi) + 1.5 * ln(split.x.hi)
                - self.ln_sqrt_nu
                + step
        }
    }

    /// The density at `|t| = s` as a product of the beta density and its
    /// change of variables, while every factor and the product stay in
    /// range; `None` where the logarithm must be used instead.
    fn direct_density(&self, s: f64) -> Option<f64> {
        let split = self.split(s);
        if split.far && split.x.hi < TINY_X {
            return None;
        }
        if split.far {
            let x = split.x;
            let step = 0.5 * (self.nu + 1.0) * (x.lo / x.hi);
            let g = density(self.half, 0.5, x.hi);
            density_product(
                g,
                &[
                    x.hi,
                    sqrt(x.hi),
                    sqrt(split.z.hi),
                    1.0 / self.sqrt_nu,
                    exp(step),
                ],
            )
        } else if split.z.hi < TINY_Z {
            Some(self.peak * exp(-0.5 * (self.nu + 1.0) * split.z.hi))
        } else {
            let z = split.z;
            let step = -0.5 * (self.nu + 1.0) * (z.lo / split.x.hi);
            let g = density(0.5, self.half, z.hi);
            density_product(
                g,
                &[
                    sqrt(z.hi),
                    split.x.hi,
                    sqrt(split.x.hi),
                    1.0 / self.sqrt_nu,
                    exp(step),
                ],
            )
        }
    }

    pub(crate) fn pdf(&self, t: f64) -> f64 {
        if t.is_nan() {
            return f64::NAN;
        }
        if self.normal {
            return standard_density_scaled(Dw::exact(t), 1.0, 0);
        }
        if t.is_infinite() {
            return 0.0;
        }
        let s = t.abs();
        self.direct_density(s).unwrap_or_else(|| {
            let split = self.split(s);
            if split.far {
                exp_scaled(self.ln_far_density(s, &split), 1.0, 0)
            } else {
                exp(self.ln_density_at(s))
            }
        })
    }

    pub(crate) fn ln_pdf(&self, t: f64) -> f64 {
        if t.is_nan() {
            return f64::NAN;
        }
        if self.normal {
            let value = standard_ln_density(Dw::exact(t));
            return value.hi + value.lo;
        }
        if t.is_infinite() {
            return f64::NEG_INFINITY;
        }
        let s = t.abs();
        // The density to a few ulps gives its logarithm to as many units of
        // 2^-53 absolute, where the sum of logarithms would cancel.
        match self.direct_density(s).filter(|v| is_normal_positive(*v)) {
            Some(value) => ln(value),
            None => self.ln_density_at(s),
        }
    }

    /// `|t|` with `P(|T| > |t|) = tail` for `tail` in `(0, 1]`.
    fn magnitude(&self, tail: f64) -> f64 {
        // Where the root's x = nu / (nu + t^2) falls below TINY_X, invert
        // the leading term: ln x = (ln tail + ln(a B(a, 1/2))) / a and
        // t = sqrt(nu / x).
        let ln_tail = ln_dw(tail);
        if (ln_tail.hi + self.ln_tail_constant) / self.half < TINY_LN_X {
            let ln_x = div(
                add_f64(ln_tail, self.ln_tail_constant),
                Dw::exact(self.half),
            );
            return exp_scaled(mul_f64(add(self.ln_nu, ln_x.neg()), 0.5), 1.0, 0);
        }
        if tail <= self.boundary {
            let x = <f64 as FloatElement>::ibeta_inv(self.half, 0.5, tail);
            self.sqrt_nu * sqrt(1.0 - x) / sqrt(x)
        } else {
            let z = <f64 as FloatElement>::ibetac_inv(0.5, self.half, tail);
            self.sqrt_nu * sqrt(z) / sqrt(1.0 - z)
        }
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        let Some(p) = unit(p) else {
            return f64::NAN;
        };
        if self.normal {
            return standard_quantile(p).hi;
        }
        if p == 0.0 {
            return f64::NEG_INFINITY;
        }
        if p == 1.0 {
            return f64::INFINITY;
        }
        if p == 0.5 {
            return 0.0;
        }
        if p < 0.5 {
            -self.magnitude(2.0 * p)
        } else {
            self.magnitude(2.0 * (1.0 - p))
        }
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        -self.quantile(q) + 0.0
    }

    pub(crate) fn mean(&self) -> Option<f64> {
        (self.nu > 1.0).then_some(0.0)
    }

    pub(crate) fn variance(&self) -> Option<f64> {
        (self.nu > 2.0).then(|| self.nu / (self.nu - 2.0))
    }
}

/// Student's `t` distribution with `nu` degrees of freedom.
///
/// With `x = nu / (nu + t^2)` and `z = t^2 / (nu + t^2) = 1 - x`, both as
/// double words, `P(|T| > |t|)` is `I_x(nu/2, 1/2)` where `t^2 >= nu` and
/// `1 - I_z(1/2, nu/2)` (Eunomia's `ibetac`) below, so neither tail
/// cancels; the density is the beta density on the same side times its
/// change of variables. From `nu = 2^80` the distribution is evaluated as
/// the standard normal, which it equals to rounding wherever the normal
/// tail is representable.
///
/// ```
/// use tyche_core::{ContinuousDistribution, StudentT};
///
/// let t = StudentT::new(1.0_f64).unwrap(); // Cauchy
/// assert!((t.cdf(1.0) - 0.75).abs() < 1e-16);
/// assert!((t.quantile(0.975) - 12.706_204_736_174_698).abs() < 1e-13);
/// assert_eq!(t.mean(), None);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StudentT<T> {
    degrees_of_freedom: T,
    core: StudentCore,
}

impl<T: RealField> StudentT<T> {
    /// Student `t` distribution with `degrees_of_freedom` degrees of
    /// freedom.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite `nu`,
    /// [`DistributionError::NotPositive`] for `nu <= 0`, and
    /// [`DistributionError::Subnormal`] for `nu` below the normal range.
    pub fn new(degrees_of_freedom: T) -> Result<Self, DistributionError> {
        let nu = shape_parameter(degrees_of_freedom.to_f64(), "degrees_of_freedom")?;
        Ok(Self {
            degrees_of_freedom,
            core: StudentCore::new(nu),
        })
    }

    /// Degrees of freedom `nu`.
    #[must_use]
    pub fn degrees_of_freedom(&self) -> T {
        self.degrees_of_freedom
    }
}

continuous_via_core!(StudentT);

/// The beta arguments of an `F` value.
#[derive(Clone, Copy)]
enum FisherArgument {
    Nan,
    Negative,
    Zero,
    Infinite,
    /// `w = d1 x / (d1 x + d2) <= 1/2`; `v = 1 - w`; `ratio = d1 / (d1 x +
    /// d2)`.
    Lower {
        w: Dw,
        v: Dw,
        ratio: f64,
    },
    /// `v = d2 / (d1 x + d2) < 1/2`.
    Upper {
        w: Dw,
        v: Dw,
        ratio: f64,
    },
}

/// Binary64 core of [`FisherF`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct FisherCore {
    d1: f64,
    d2: f64,
    a: f64,
    b: f64,
    /// `ln d1`, `ln d2` as double words.
    ln_d1: Dw,
    ln_d2: Dw,
    /// `ln(a B(a, b)) = ln(a + b) + ln B(a + 1, b)` and `ln(b B(a, b))`:
    /// the tails below the normal range are `w^a / (a B(a, b))` and
    /// `v^b / (b B(a, b))`, and `ln(1 / B) = ln a - ln(a B)`.
    ln_lower_constant: f64,
    ln_upper_constant: f64,
    /// `I_(1/2)(a, b)` and `1 - I_(1/2)(a, b)`: the probabilities at
    /// `d1 x = d2`.
    lower_boundary: f64,
    upper_boundary: f64,
}

impl FisherCore {
    fn new(d1: f64, d2: f64) -> Self {
        let (a, b) = (0.5 * d1, 0.5 * d2);
        Self {
            d1,
            d2,
            a,
            b,
            ln_d1: ln_dw(d1),
            ln_d2: ln_dw(d2),
            ln_lower_constant: ln(a + b) + <f64 as FloatElement>::ln_beta(a + 1.0, b),
            ln_upper_constant: ln(a + b) + <f64 as FloatElement>::ln_beta(b + 1.0, a),
            lower_boundary: ibeta(a, b, 0.5),
            upper_boundary: ibetac(a, b, 0.5),
        }
    }

    fn argument(&self, x: f64) -> FisherArgument {
        if x.is_nan() {
            return FisherArgument::Nan;
        }
        if x < 0.0 {
            return FisherArgument::Negative;
        }
        if x == 0.0 {
            return FisherArgument::Zero;
        }
        if x.is_infinite() {
            return FisherArgument::Infinite;
        }
        let y = two_prod(self.d1, x);
        let (w, v, ratio) = if y.hi.is_finite() {
            let mut total = add_f64(y, self.d2);
            let (mut y, mut d1, mut d2) = (y, self.d1, self.d2);
            if !total.hi.is_finite() {
                y = Dw {
                    hi: 0.5 * y.hi,
                    lo: 0.5 * y.lo,
                };
                (d1, d2) = (0.5 * d1, 0.5 * d2);
                total = add_f64(y, d2);
            }
            (
                div(y, total),
                div(Dw::exact(d2), total),
                div(Dw::exact(d1), total).hi,
            )
        } else {
            // d1 x overflows: v = (d2 / d1) / x and d1 / (d1 x + d2) = 1 / x
            // to rounding (d2 is negligible beside d1 x).
            let v = div(div(Dw::exact(self.d2), Dw::exact(self.d1)), Dw::exact(x));
            (add_f64(v.neg(), 1.0), v, 1.0 / x)
        };
        if w.hi <= 0.5 {
            FisherArgument::Lower { w, v, ratio }
        } else {
            FisherArgument::Upper { w, v, ratio }
        }
    }

    /// `ln w = ln d1 + ln x - ln d2` for `w = d1 x / (d1 x + d2)` below the
    /// normal range (`d2` swamps `d1 x`).
    fn tiny_ln_w(&self, x: f64) -> Dw {
        add(add(self.ln_d1, ln_dw(x)), self.ln_d2.neg())
    }

    /// `ln v = ln d2 - ln d1 - ln x` for `v = d2 / (d1 x + d2)` below the
    /// normal range.
    fn tiny_ln_v(&self, x: f64) -> Dw {
        add(add(self.ln_d2, ln_dw(x).neg()), self.ln_d1.neg())
    }

    /// `ln I_w(a, b) = a ln w - ln(a B(a, b))` for `w` below the normal
    /// range, as a double word.
    fn tiny_ln_lower(&self, x: f64) -> Dw {
        add_f64(mul_f64(self.tiny_ln_w(x), self.a), -self.ln_lower_constant)
    }

    /// `ln I_v(b, a)` for `v` below the normal range.
    fn tiny_ln_upper(&self, x: f64) -> Dw {
        add_f64(mul_f64(self.tiny_ln_v(x), self.b), -self.ln_upper_constant)
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        match self.argument(x) {
            FisherArgument::Nan => f64::NAN,
            FisherArgument::Negative | FisherArgument::Zero => 0.0,
            FisherArgument::Infinite => 1.0,
            FisherArgument::Lower { w, .. } if w.hi < f64::MIN_POSITIVE => {
                exp_scaled(self.tiny_ln_lower(x), 1.0, 0)
            }
            FisherArgument::Lower { w, .. } => {
                ibeta(self.a, self.b, w.hi) + density(self.a, self.b, w.hi) * w.lo
            }
            FisherArgument::Upper { v, .. } if v.hi < f64::MIN_POSITIVE => {
                -<f64 as FloatElement>::exp_m1(self.tiny_ln_upper(x).hi)
            }
            FisherArgument::Upper { v, .. } => {
                ibetac(self.b, self.a, v.hi) - density(self.b, self.a, v.hi) * v.lo
            }
        }
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        match self.argument(x) {
            FisherArgument::Nan => f64::NAN,
            FisherArgument::Negative | FisherArgument::Zero => 1.0,
            FisherArgument::Infinite => 0.0,
            FisherArgument::Lower { w, .. } if w.hi < f64::MIN_POSITIVE => {
                -<f64 as FloatElement>::exp_m1(self.tiny_ln_lower(x).hi)
            }
            FisherArgument::Lower { w, .. } => {
                ibetac(self.a, self.b, w.hi) - density(self.a, self.b, w.hi) * w.lo
            }
            FisherArgument::Upper { v, .. } if v.hi < f64::MIN_POSITIVE => {
                exp_scaled(self.tiny_ln_upper(x), 1.0, 0)
            }
            FisherArgument::Upper { v, .. } => {
                ibeta(self.b, self.a, v.hi) + density(self.b, self.a, v.hi) * v.lo
            }
        }
    }

    /// The density at `x = 0`: unbounded for `d1 < 2`, 1 for `d1 = 2`, zero
    /// above.
    fn density_at_zero(&self) -> f64 {
        if self.d1 < 2.0 {
            f64::INFINITY
        } else if self.d1 == 2.0 {
            1.0
        } else {
            0.0
        }
    }

    /// `ln(d1 / (d1 x + d2))`: from the ratio where it is a positive finite
    /// number, otherwise (it overflows for `d1` near the largest number and
    /// `d1 x + d2 < 1`) from the logarithms.
    fn ln_ratio(&self, x: f64, ratio: f64) -> f64 {
        if ratio > 0.0 && ratio.is_finite() {
            return ln(ratio);
        }
        let total = add_f64(two_prod(self.d1, x), self.d2);
        add(self.ln_d1, ln_dw(total.hi).neg()).hi
    }

    /// `ln` of the density as a double word. Where `w` and `v` are normal,
    /// Eunomia's beta log-density plus `ln(dw/dx) = ln(v d1 / (d1 x + d2))`
    /// (its `ln Gamma` terms, which cancel for large degrees of freedom, stay
    /// apart inside it). Where one of them is below the normal range, `a ln
    /// w + b ln v - ln x - ln B(a, b)` with that logarithm from `ln d1`,
    /// `ln d2` and `ln x` as double words, the other logarithm `-w` or `-v`
    /// (below rounding), and `ln(1 / B) = ln a - ln(a B(a, b))`, so the
    /// constant does not carry `ln B ~ -ln a` for small `a`.
    fn log_density(&self, x: f64, argument: FisherArgument) -> Dw {
        let (ln_w, ln_v) = match argument {
            FisherArgument::Nan => return Dw::exact(f64::NAN),
            FisherArgument::Negative | FisherArgument::Infinite => {
                return Dw::exact(f64::NEG_INFINITY);
            }
            FisherArgument::Zero => return Dw::exact(ln(self.density_at_zero())),
            FisherArgument::Lower { w, .. } if w.hi < f64::MIN_POSITIVE => {
                (self.tiny_ln_w(x), Dw::exact(0.0))
            }
            FisherArgument::Upper { v, .. } if v.hi < f64::MIN_POSITIVE => {
                (Dw::exact(0.0), self.tiny_ln_v(x))
            }
            FisherArgument::Lower { w, v, ratio } => {
                // Eunomia's log-density keeps ln Gamma's large terms apart
                // (they cancel for large degrees of freedom), then the change
                // of variables dw/dx = v d1 / (d1 x + d2).
                let step = (self.a - 1.0) * (w.lo / w.hi) - (self.b - 1.0) * (w.lo / v.hi);
                let sum = two_sum(
                    ln_density(self.a, self.b, w.hi),
                    ln(v.hi) + self.ln_ratio(x, ratio),
                );
                return add_f64(sum, step);
            }
            FisherArgument::Upper { w, v, ratio } => {
                let step = (self.b - 1.0) * (v.lo / v.hi) - (self.a - 1.0) * (v.lo / w.hi);
                let sum = two_sum(
                    ln_density(self.b, self.a, v.hi),
                    ln(v.hi) + self.ln_ratio(x, ratio),
                );
                return add_f64(sum, step);
            }
        };
        let ln_a = add(self.ln_d1, ln_2_times(-1));
        let sum = add(mul_f64(ln_w, self.a), mul_f64(ln_v, self.b));
        add_f64(add(add(sum, ln_dw(x).neg()), ln_a), -self.ln_lower_constant)
    }

    /// The density as a product of the beta density and its change of
    /// variables, while every factor and the product stay in range; `None`
    /// where the logarithm must be used instead.
    fn direct_density(&self, argument: &FisherArgument) -> Option<f64> {
        match *argument {
            FisherArgument::Lower { w, v, ratio } if w.hi >= f64::MIN_POSITIVE => {
                let step = (self.a - 1.0) * (w.lo / w.hi) - (self.b - 1.0) * (w.lo / v.hi);
                let g = density(self.a, self.b, w.hi);
                density_product(g, &[exp(step), v.hi, ratio])
            }
            FisherArgument::Upper { w, v, ratio } if v.hi >= f64::MIN_POSITIVE => {
                let step = (self.b - 1.0) * (v.lo / v.hi) - (self.a - 1.0) * (v.lo / w.hi);
                let g = density(self.b, self.a, v.hi);
                density_product(g, &[exp(step), v.hi, ratio])
            }
            _ => None,
        }
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        let argument = self.argument(x);
        // The density to a few ulps gives its logarithm to as many units of
        // 2^-53 absolute, where the sum of logarithms would cancel.
        if let Some(value) = self
            .direct_density(&argument)
            .filter(|v| is_normal_positive(*v))
        {
            return ln(value);
        }
        let value = self.log_density(x, argument);
        value.hi + value.lo
    }

    pub(crate) fn pdf(&self, x: f64) -> f64 {
        let argument = self.argument(x);
        match argument {
            FisherArgument::Nan => f64::NAN,
            FisherArgument::Negative | FisherArgument::Infinite => 0.0,
            FisherArgument::Zero => self.density_at_zero(),
            _ => self
                .direct_density(&argument)
                .unwrap_or_else(|| exp_scaled(self.log_density(x, argument), 1.0, 0)),
        }
    }

    fn ratio_to_x(&self, numerator: f64, denominator: f64) -> f64 {
        if numerator == 0.0 {
            return 0.0;
        }
        if denominator == 0.0 {
            return f64::INFINITY;
        }
        let (n, en) = frexp(numerator);
        let (d, ed) = frexp(denominator);
        let (p, ep) = frexp(self.d2);
        let (q, eq) = frexp(self.d1);
        scale2((p * n) / (q * d), en + ep - ed - eq)
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| {
            if p == 0.0 {
                0.0
            } else if p == 1.0 {
                f64::INFINITY
            } else if p <= self.lower_boundary {
                let w = <f64 as FloatElement>::ibeta_inv(self.a, self.b, p);
                self.ratio_to_x(w, 1.0 - w)
            } else {
                let v = <f64 as FloatElement>::ibetac_inv(self.b, self.a, p);
                self.ratio_to_x(1.0 - v, v)
            }
        })
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| {
            if q == 0.0 {
                f64::INFINITY
            } else if q == 1.0 {
                0.0
            } else if q >= self.upper_boundary {
                let w = <f64 as FloatElement>::ibetac_inv(self.a, self.b, q);
                self.ratio_to_x(w, 1.0 - w)
            } else {
                let v = <f64 as FloatElement>::ibeta_inv(self.b, self.a, q);
                self.ratio_to_x(1.0 - v, v)
            }
        })
    }

    pub(crate) fn mean(&self) -> Option<f64> {
        (self.d2 > 2.0).then(|| self.d2 / (self.d2 - 2.0))
    }

    pub(crate) fn variance(&self) -> Option<f64> {
        (self.d2 > 4.0).then(|| {
            let mean = self.d2 / (self.d2 - 2.0);
            2.0 * mean * mean * ((self.d1 + self.d2 - 2.0) / self.d1) / (self.d2 - 4.0)
        })
    }
}

/// Fisher-Snedecor `F` distribution with `d1` and `d2` degrees of freedom.
///
/// With `w = d1 x / (d1 x + d2)` and `v = d2 / (d1 x + d2) = 1 - w` as
/// double words, `P(F <= x) = I_w(d1/2, d2/2)` where `w <= 1/2` and
/// `1 - I_v(d2/2, d1/2)` (Eunomia's `ibetac`) above, so neither tail
/// cancels; the density is the beta density on the same side times
/// `v d1 / (d1 x + d2)`.
///
/// ```
/// use tyche_core::{ContinuousDistribution, FisherF};
///
/// let f = FisherF::new(2.0_f64, 2.0).unwrap();
/// // F(2, 2): P(F <= x) = x / (1 + x).
/// assert!((f.cdf(3.0) - 0.75).abs() < 1e-16);
/// assert!((f.quantile(0.75) - 3.0).abs() < 1e-14);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FisherF<T> {
    numerator: T,
    denominator: T,
    core: FisherCore,
}

impl<T: RealField> FisherF<T> {
    /// `F` distribution with `numerator` (`d1`) and `denominator` (`d2`)
    /// degrees of freedom.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite parameter,
    /// [`DistributionError::NotPositive`] for a parameter `<= 0`,
    /// [`DistributionError::Subnormal`] for one below the normal range, and
    /// [`DistributionError::TooLarge`] for one above `2^46`.
    pub fn new(numerator: T, denominator: T) -> Result<Self, DistributionError> {
        let d1 = wide_enough(
            shape_parameter(numerator.to_f64(), "numerator")?,
            "numerator",
        )?;
        let d2 = wide_enough(
            shape_parameter(denominator.to_f64(), "denominator")?,
            "denominator",
        )?;
        Ok(Self {
            numerator,
            denominator,
            core: FisherCore::new(d1, d2),
        })
    }

    /// Numerator degrees of freedom `d1`.
    #[must_use]
    pub fn numerator_degrees_of_freedom(&self) -> T {
        self.numerator
    }

    /// Denominator degrees of freedom `d2`.
    #[must_use]
    pub fn denominator_degrees_of_freedom(&self) -> T {
        self.denominator
    }
}

continuous_via_core!(FisherF);

/// Binary64 core of [`Bernoulli`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BernoulliCore {
    p: f64,
    q: f64,
}

impl BernoulliCore {
    pub(crate) fn pmf(&self, k: u64) -> f64 {
        match k {
            0 => self.q,
            1 => self.p,
            _ => 0.0,
        }
    }

    pub(crate) fn ln_pmf(&self, k: u64) -> f64 {
        match k {
            0 => <f64 as FloatElement>::ln_1p(-self.p),
            1 => ln(self.p),
            _ => f64::NEG_INFINITY,
        }
    }

    pub(crate) fn cdf(&self, k: u64) -> f64 {
        if k == 0 { self.q } else { 1.0 }
    }

    pub(crate) fn sf(&self, k: u64) -> f64 {
        if k == 0 { self.p } else { 0.0 }
    }

    fn lower(&self) -> u64 {
        u64::from(self.p == 1.0)
    }

    fn upper(&self) -> u64 {
        u64::from(self.p > 0.0)
    }

    pub(crate) fn quantile(&self, p: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let p = unit(p)?;
        Some(if p == 0.0 {
            self.lower()
        } else if p == 1.0 {
            self.upper()
        } else {
            u64::from(round(self.q) < p)
        })
    }

    pub(crate) fn isf(&self, q: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let q = unit(q)?;
        Some(if q == 1.0 {
            self.lower()
        } else if q == 0.0 {
            self.upper()
        } else {
            u64::from(round(self.p) > q)
        })
    }

    pub(crate) fn mean(&self) -> f64 {
        self.p
    }

    pub(crate) fn variance(&self) -> f64 {
        self.p * self.q
    }
}

/// Bernoulli distribution: 1 with probability `p`, 0 otherwise.
///
/// ```
/// use tyche_core::{Bernoulli, DiscreteDistribution};
///
/// let coin = Bernoulli::new(0.25_f64).unwrap();
/// assert_eq!(coin.pmf(0), 0.75);
/// assert_eq!(coin.quantile(0.8), Some(1));
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bernoulli<T> {
    probability: T,
    core: BernoulliCore,
}

impl<T: RealField> Bernoulli<T> {
    /// Bernoulli distribution with success probability `probability`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for NaN and
    /// [`DistributionError::NotProbability`] outside `[0, 1]`.
    pub fn new(probability: T) -> Result<Self, DistributionError> {
        let p = self::probability(probability.to_f64(), "probability")?;
        Ok(Self {
            probability,
            core: BernoulliCore { p, q: 1.0 - p },
        })
    }

    /// Success probability `p`.
    #[must_use]
    pub fn probability(&self) -> T {
        self.probability
    }
}

discrete_via_core!(Bernoulli);

/// Largest binomial trial count: `2^53 - 1`, so `n` and `n + 1` are exact.
pub(crate) const MAX_TRIALS: u64 = (1 << 53) - 1;

/// Binary64 core of [`Binomial`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct BinomialCore {
    n: u64,
    p: f64,
    q: f64,
}

impl BinomialCore {
    #[expect(clippy::cast_precision_loss, reason = "n < 2^53 is exact in binary64")]
    fn trials(&self) -> f64 {
        self.n as f64
    }

    pub(crate) fn pmf(&self, k: u64) -> f64 {
        if k > self.n {
            return 0.0;
        }
        let rest = successor(self.n - k);
        // Two roundings can carry a certain outcome's mass just above 1.
        (density(successor(k), rest, self.p) / successor(self.n)).min(1.0)
    }

    pub(crate) fn ln_pmf(&self, k: u64) -> f64 {
        if k > self.n {
            return f64::NEG_INFINITY;
        }
        let mass = self.pmf(k);
        if is_normal_positive(mass) {
            // The mass to a few ulps gives its logarithm to as many units of
            // 2^-53 absolute, where `ln g - ln(n + 1)` would cancel.
            return ln(mass);
        }
        let rest = successor(self.n - k);
        let value = ln_density(successor(k), rest, self.p);
        if !value.is_finite() {
            return value;
        }
        let sum = add(Dw::exact(value), ln_dw(successor(self.n)).neg());
        sum.hi + sum.lo
    }

    pub(crate) fn cdf(&self, k: u64) -> f64 {
        if k >= self.n {
            return 1.0;
        }
        #[expect(clippy::cast_precision_loss, reason = "n - k < 2^53")]
        let rest = (self.n - k) as f64;
        ibetac(successor(k), rest, self.p)
    }

    pub(crate) fn sf(&self, k: u64) -> f64 {
        if k >= self.n {
            return 0.0;
        }
        #[expect(clippy::cast_precision_loss, reason = "n - k < 2^53")]
        let rest = (self.n - k) as f64;
        ibeta(successor(k), rest, self.p)
    }

    fn lower(&self) -> u64 {
        if self.p == 1.0 { self.n } else { 0 }
    }

    fn upper(&self) -> u64 {
        if self.p == 0.0 { 0 } else { self.n }
    }

    fn start(&self, z: f64) -> u64 {
        let n = self.trials();
        let deviation = sqrt(n * self.p * self.q);
        let skew = if deviation > 0.0 {
            (self.q - self.p) / deviation
        } else {
            0.0
        };
        guess(cornish_fisher(n * self.p, deviation, skew, z))
    }

    pub(crate) fn quantile(&self, p: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let p = unit(p)?;
        if p == 0.0 {
            return Some(self.lower());
        }
        if p == 1.0 {
            return Some(self.upper());
        }
        let z = standard_quantile(p).hi;
        smallest_holding(self.start(z), 0, Some(self.n), |k| round(self.cdf(k)) >= p)
    }

    pub(crate) fn isf(&self, q: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let q = unit(q)?;
        if q == 1.0 {
            return Some(self.lower());
        }
        if q == 0.0 {
            return Some(self.upper());
        }
        let z = -standard_quantile(q).hi;
        smallest_holding(self.start(z), 0, Some(self.n), |k| round(self.sf(k)) <= q)
    }

    pub(crate) fn mean(&self) -> f64 {
        self.trials() * self.p
    }

    pub(crate) fn variance(&self) -> f64 {
        self.trials() * self.p * self.q
    }
}

/// Binomial distribution: successes in `n` independent trials of
/// probability `p`.
///
/// The mass `C(n, k) p^k (1-p)^(n-k)` is Eunomia's beta density
/// `ibeta_derivative(k + 1, n - k + 1, p) / (n + 1)`, rounded twice;
/// `P(X <= k) = 1 - I_p(k + 1, n - k)` (Eunomia's `ibetac`) and
/// `P(X > k) = I_p(k + 1, n - k)`.
///
/// ```
/// use tyche_core::{Binomial, DiscreteDistribution};
///
/// let binomial = Binomial::new(10, 0.5_f64).unwrap();
/// assert!((binomial.pmf(5) - 252.0 / 1024.0).abs() < 1e-16);
/// assert!((binomial.cdf(2) - 56.0 / 1024.0).abs() < 1e-17);
/// assert_eq!(binomial.quantile(0.5), Some(5));
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Binomial<T> {
    trials: u64,
    probability: T,
    core: BinomialCore,
}

impl<T: RealField> Binomial<T> {
    /// Binomial distribution with `trials` trials and success probability
    /// `probability`.
    ///
    /// # Errors
    /// [`DistributionError::TooManyTrials`] from `2^53` trials,
    /// [`DistributionError::NonFinite`] for a NaN probability and
    /// [`DistributionError::NotProbability`] outside `[0, 1]`.
    pub fn new(trials: u64, probability: T) -> Result<Self, DistributionError> {
        if trials > MAX_TRIALS {
            return Err(DistributionError::TooManyTrials);
        }
        let p = self::probability(probability.to_f64(), "probability")?;
        Ok(Self {
            trials,
            probability,
            core: BinomialCore {
                n: trials,
                p,
                q: 1.0 - p,
            },
        })
    }

    /// Number of trials `n`.
    #[must_use]
    pub fn trials(&self) -> u64 {
        self.trials
    }

    /// Success probability `p`.
    #[must_use]
    pub fn probability(&self) -> T {
        self.probability
    }
}

discrete_via_core!(Binomial);
