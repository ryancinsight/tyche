//! Gamma, chi-square and Poisson distributions, through Eunomia's
//! regularized incomplete gamma functions, their inverses and the gamma
//! density `x^(a-1) e^-x / Gamma(a)` (`gamma_p_derivative`).

#![expect(
    clippy::float_cmp,
    reason = "exact comparisons with support endpoints and the probabilities 0, 1/2 and 1 are intended"
)]

use eunomia::{FloatElement, NumericElement, RealField};

use super::error::{DistributionError, positive, shape_parameter, wide_enough};
use super::kernel::{
    Dw, add, add_f64, div, exp_scaled, frexp, is_normal_positive, ln_2_times, ln_dw, mul, scale2,
    scaled_product, smallest_holding,
};
use super::normal::standard_quantile;
use super::{continuous_via_core, discrete_via_core, unit};

/// Binary64 core of [`Gamma`] and [`ChiSquared`]: shape `k`, scale `theta`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GammaCore {
    shape: f64,
    scale: f64,
    /// `ln theta` as a double word.
    ln_scale: Dw,
    scale_mantissa: f64,
    scale_exponent: i32,
}

/// Shapes below `2^-7`, where `P(k, y)` below the normal range of `y` can
/// be close to 1 and its complement is formed from its logarithm.
const SMALL_SHAPE: f64 = 0.007_812_5;

/// `(-1)^j zeta(j) / j` for `j = 1 ..= 10`, with `zeta(1)` replaced by
/// Euler's constant: `ln Gamma(1 + k) = k sum a_j k^(j-1)` (DLMF 5.7.3).
const LN_GAMMA_1P: [f64; 10] = [
    -0.577_215_664_901_532_9,
    0.822_467_033_424_113_2,
    -0.400_685_634_386_531_43,
    0.270_580_808_427_784_54,
    -0.207_385_551_028_673_98,
    0.169_557_176_997_408_2,
    -0.144_049_896_768_846_1,
    0.125_509_669_524_743_04,
    -0.111_334_265_869_564_69,
    0.100_099_457_512_781_8,
];

/// `ln Gamma(1 + k)` for `0 < k < 2^-7` from its Taylor series at 1,
/// without rounding `1 + k` (the omitted terms are below `2^-60` relative).
fn ln_gamma_1p_small(k: f64) -> f64 {
    let series = LN_GAMMA_1P
        .iter()
        .rev()
        .fold(0.0, |sum, &coefficient| sum * k + coefficient);
    k * series
}

/// Binary exponent to which a quotient `y = x / theta` below the normal
/// range is moved: `y = y_s 2^n` with `y_s` near `2^-600`, where
/// `e^-y_s = 1` to rounding just as `e^-y` is.
const TINY_EXPONENT: i32 = -600;

/// `1e-289` (about `2^-960`): below it a gamma root is taken from the
/// leading term of the lower series in logarithms.
const TINY_ROOT: f64 = 1.0e-289;

/// Where `x / theta` lands.
enum Argument {
    Nan,
    /// `x <= 0`; carries `x == 0`.
    Below(bool),
    /// `x / theta` overflows or `x` is infinite.
    Above,
    /// `x / theta` is below the normal range: `y = y_s 2^n`, `y_s` a double
    /// word near `2^-600`.
    Tiny {
        scaled: Dw,
        n: i32,
    },
    Normal(Dw),
}

impl GammaCore {
    fn new(shape: f64, scale: f64) -> Self {
        let (scale_mantissa, scale_exponent) = frexp(scale);
        Self {
            shape,
            scale,
            ln_scale: ln_dw(scale),
            scale_mantissa,
            scale_exponent,
        }
    }

    fn argument(&self, x: f64) -> Argument {
        if x.is_nan() {
            return Argument::Nan;
        }
        if x <= 0.0 {
            return Argument::Below(x == 0.0);
        }
        if x.is_infinite() {
            return Argument::Above;
        }
        let (mantissa, exponent) = frexp(x);
        // y = (m_x / m_theta) 2^(e_x - e_theta), the ratio in (1/2, 2).
        let ratio = div(Dw::exact(mantissa), Dw::exact(self.scale_mantissa));
        let shift = exponent - self.scale_exponent;
        if shift > 1025 {
            return Argument::Above;
        }
        if shift < -1020 {
            let scale = |v: f64| scale2(v, TINY_EXPONENT);
            return Argument::Tiny {
                scaled: Dw {
                    hi: scale(ratio.hi),
                    lo: scale(ratio.lo),
                },
                n: shift - TINY_EXPONENT,
            };
        }
        let y = Dw {
            hi: scale2(ratio.hi, shift),
            lo: scale2(ratio.lo, shift),
        };
        if !y.hi.is_finite() {
            Argument::Above
        } else if y.hi < f64::MIN_POSITIVE {
            // Rare: just below the normal range after rounding; redo at the
            // tiny scale.
            Argument::Tiny {
                scaled: Dw {
                    hi: scale2(ratio.hi, TINY_EXPONENT),
                    lo: scale2(ratio.lo, TINY_EXPONENT),
                },
                n: shift - TINY_EXPONENT,
            }
        } else {
            Argument::Normal(y)
        }
    }

    /// `d ln f / dy` of the gamma density in `y`, times `y_lo`.
    fn density_step(&self, y: Dw) -> f64 {
        // `(k - 1) (y_lo / y_hi)`: the quotient is below `2^-53`, so the
        // product cannot overflow where `(k - 1) / y_hi` would.
        (self.shape - 1.0) * (y.lo / y.hi) - y.lo
    }

    /// `P(k, y)` for `y = y_s 2^n` below the normal range:
    /// `y^k / Gamma(k + 1) = [y_s^(k-1) / Gamma(k)] (y_s / k) 2^(n k)` (the
    /// next term is below `y < 2^-1022` relative), with the bracket
    /// Eunomia's gamma density at `y_s` and `2^(n k)` applied through a
    /// double-word exponent, so neither `ln y` nor `Gamma(k + 1)` is rounded
    /// on the way.
    fn tiny_lower(&self, scaled: Dw, n: i32) -> f64 {
        let density = <f64 as FloatElement>::gamma_p_derivative(self.shape, scaled.hi);
        if density == 0.0 || !density.is_finite() {
            return <f64 as FloatElement>::exp(self.tiny_ln_density(scaled, n, true));
        }
        let (dm, de) = frexp(density);
        let (ym, ye) = frexp(scaled.hi);
        let (km, ke) = frexp(self.shape);
        let exponent = add_f64(
            mul(Dw::exact(self.shape), ln_2_times(n)),
            self.shape * scaled.lo / scaled.hi,
        );
        exp_scaled(exponent, dm * ym / km, de + ye - ke)
    }

    /// `ln P(k, y)` (`lower`) or `ln` of the density in `x` (otherwise) for
    /// `y = y_s 2^n` below the normal range, as one double-word sum.
    fn tiny_ln_density(&self, scaled: Dw, n: i32, lower: bool) -> f64 {
        let ln_density = <f64 as FloatElement>::ln_gamma_p_derivative(self.shape, scaled.hi);
        let mut sum = add_f64(mul(Dw::exact(self.shape), ln_2_times(n)), ln_density);
        if lower {
            // times y_s / k
            sum = add(sum, ln_dw(scaled.hi));
            sum = add(sum, ln_dw(self.shape).neg());
            sum = add_f64(sum, self.shape * scaled.lo / scaled.hi);
        } else {
            // times 2^-n / theta
            sum = add(sum, ln_2_times(n).neg());
            sum = add(sum, self.ln_scale.neg());
            sum = add_f64(sum, (self.shape - 1.0) * scaled.lo / scaled.hi);
        }
        sum.hi + sum.lo
    }

    /// Density at `y = y_s 2^n` below the normal range:
    /// `[y_s^(k-1) / Gamma(k)] 2^(n k) 2^-n / theta`.
    fn tiny_density(&self, scaled: Dw, n: i32) -> f64 {
        let density = <f64 as FloatElement>::gamma_p_derivative(self.shape, scaled.hi);
        if density == 0.0 || !density.is_finite() {
            return <f64 as FloatElement>::exp(self.tiny_ln_density(scaled, n, false));
        }
        let (dm, de) = frexp(density);
        let exponent = add_f64(
            mul(Dw::exact(self.shape), ln_2_times(n)),
            (self.shape - 1.0) * scaled.lo / scaled.hi,
        );
        exp_scaled(
            exponent,
            dm / self.scale_mantissa,
            de - n - self.scale_exponent,
        )
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        match self.argument(x) {
            Argument::Nan => f64::NAN,
            Argument::Below(_) => 0.0,
            Argument::Above => 1.0,
            Argument::Tiny { scaled, n } => self.tiny_lower(scaled, n),
            Argument::Normal(y) => {
                let lower = <f64 as FloatElement>::gamma_p(self.shape, y.hi);
                if y.lo == 0.0 {
                    lower
                } else {
                    lower + <f64 as FloatElement>::gamma_p_derivative(self.shape, y.hi) * y.lo
                }
            }
        }
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        match self.argument(x) {
            Argument::Nan => f64::NAN,
            Argument::Below(_) => 1.0,
            Argument::Above => 0.0,
            Argument::Tiny { scaled, n } => {
                if self.shape < SMALL_SHAPE {
                    // P is near 1 (k ln y is small): 1 - P = -expm1(ln P)
                    // with ln P = k ln y - ln Gamma(1 + k) as a double word.
                    let ln_y = add_f64(add(ln_dw(scaled.hi), ln_2_times(n)), scaled.lo / scaled.hi);
                    let ln_lower = add_f64(
                        mul(Dw::exact(self.shape), ln_y),
                        -ln_gamma_1p_small(self.shape),
                    );
                    -<f64 as FloatElement>::exp_m1(ln_lower.hi)
                        - <f64 as FloatElement>::exp(ln_lower.hi) * ln_lower.lo
                } else {
                    // P <= y^(1/128) < 0.004: no cancellation.
                    1.0 - self.tiny_lower(scaled, n)
                }
            }
            Argument::Normal(y) => {
                let upper = <f64 as FloatElement>::gamma_q(self.shape, y.hi);
                if y.lo == 0.0 {
                    upper
                } else {
                    upper - <f64 as FloatElement>::gamma_p_derivative(self.shape, y.hi) * y.lo
                }
            }
        }
    }

    /// The density at `x = 0`: unbounded for `k < 1`, `1 / theta` for
    /// `k = 1`, zero above.
    fn density_at_zero(&self) -> f64 {
        if self.shape < 1.0 {
            f64::INFINITY
        } else if self.shape == 1.0 {
            1.0 / self.scale
        } else {
            0.0
        }
    }

    /// The density from Eunomia's at `y` times `1 / theta`, multiplied
    /// through mantissas and exponents, while Eunomia's density is a normal
    /// number (so it carries full precision); `None` where the logarithm
    /// must be used instead.
    fn direct_density(&self, y: Dw) -> Option<f64> {
        let density = <f64 as FloatElement>::gamma_p_derivative(self.shape, y.hi);
        if !is_normal_positive(density) {
            return None;
        }
        let step = <f64 as FloatElement>::exp(self.density_step(y));
        if !(step > 0.0 && step.is_finite()) {
            return None;
        }
        let value = scaled_product(&[density, step, 1.0 / self.scale_mantissa]);
        Some(scale2(value, -self.scale_exponent))
    }

    /// `ln` of the density through Eunomia's log-density and `ln theta` as
    /// double words.
    fn log_density(&self, y: Dw) -> Dw {
        let ln_density = <f64 as FloatElement>::ln_gamma_p_derivative(self.shape, y.hi);
        add_f64(
            add_f64(self.ln_scale.neg(), ln_density),
            self.density_step(y),
        )
    }

    pub(crate) fn pdf(&self, x: f64) -> f64 {
        match self.argument(x) {
            Argument::Nan => f64::NAN,
            Argument::Below(true) => self.density_at_zero(),
            Argument::Below(false) | Argument::Above => 0.0,
            Argument::Tiny { scaled, n } => self.tiny_density(scaled, n),
            Argument::Normal(y) => self
                .direct_density(y)
                .unwrap_or_else(|| exp_scaled(self.log_density(y), 1.0, 0)),
        }
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        match self.argument(x) {
            Argument::Nan => f64::NAN,
            Argument::Below(true) => <f64 as FloatElement>::ln(self.density_at_zero()),
            Argument::Below(false) | Argument::Above => f64::NEG_INFINITY,
            Argument::Tiny { scaled, n } => {
                let density = self.tiny_density(scaled, n);
                if is_normal_positive(density) {
                    <f64 as FloatElement>::ln(density)
                } else {
                    self.tiny_ln_density(scaled, n, false)
                }
            }
            Argument::Normal(y) => match self.direct_density(y) {
                // The density to a few ulps gives its logarithm to as many
                // units of 2^-53 absolute, without the cancellation of
                // `ln f(y) - ln theta`.
                Some(density) if is_normal_positive(density) => <f64 as FloatElement>::ln(density),
                _ => {
                    let sum = self.log_density(y);
                    sum.hi + sum.lo
                }
            },
        }
    }

    /// `x = theta y` with `P(k, y) = lower`, `lower <= 1/2`. Where `y`
    /// falls below [`TINY_ROOT`] it is no longer carried by binary64 to full
    /// precision (or underflows) while `theta y` can still be normal, so
    /// `y` is taken from `P(k, y) = y^k / Gamma(k + 1)` (the next term is
    /// below `y` relative) in logarithms as double words: `ln x = (ln p +
    /// ln Gamma(k + 1)) / k + ln theta`.
    fn lower_root(&self, lower: f64) -> f64 {
        let y = <f64 as FloatElement>::gamma_p_inv(self.shape, lower);
        if y >= TINY_ROOT || lower == 0.0 {
            return y * self.scale;
        }
        let ln_gamma = <f64 as FloatElement>::lgamma(self.shape + 1.0);
        let ln_y = div(add_f64(ln_dw(lower), ln_gamma), Dw::exact(self.shape));
        exp_scaled(add(ln_y, self.ln_scale), 1.0, 0)
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| {
            if p <= 0.5 {
                self.lower_root(p)
            } else {
                <f64 as FloatElement>::gamma_q_inv(self.shape, 1.0 - p) * self.scale
            }
        })
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| {
            if q <= 0.5 {
                <f64 as FloatElement>::gamma_q_inv(self.shape, q) * self.scale
            } else {
                self.lower_root(1.0 - q)
            }
        })
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn mean(&self) -> Option<f64> {
        Some(self.shape * self.scale)
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn variance(&self) -> Option<f64> {
        Some(self.shape * self.scale * self.scale)
    }
}

/// Gamma distribution with shape `k` and scale `theta` (rate `1 / theta`).
///
/// `P(k, x / theta)` and `Q(k, x / theta)` with the quotient kept as a
/// double word and its low word applied through the density; quantiles
/// `theta P^-1(k, p)` (from `Q^-1` above one half).
///
/// ```
/// use tyche_core::{ContinuousDistribution, Gamma};
///
/// let gamma = Gamma::new(2.0_f64, 3.0).unwrap();
/// // P(2, 1) = 1 - 2/e.
/// assert!((gamma.cdf(3.0) - (1.0 - 2.0 / core::f64::consts::E)).abs() < 1e-16);
/// assert!((gamma.quantile(gamma.cdf(3.0)) - 3.0).abs() < 1e-14);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gamma<T> {
    shape: T,
    scale: T,
    core: GammaCore,
}

impl<T: RealField> Gamma<T> {
    /// Gamma distribution with shape `shape` and scale `scale`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite parameter,
    /// [`DistributionError::NotPositive`] for a parameter `<= 0`,
    /// [`DistributionError::Subnormal`] for a shape parameter below the
    /// normal range, and [`DistributionError::TooLarge`] for a shape above
    /// `2^46` with a scale that is not a power of two.
    pub fn new(shape: T, scale: T) -> Result<Self, DistributionError> {
        let k = shape_parameter(shape.to_f64(), "shape")?;
        let theta = positive(scale.to_f64(), "scale")?;
        // x / theta is exact for a power-of-two scale, so any shape works.
        if frexp(theta).0 != 0.5 {
            wide_enough(k, "shape")?;
        }
        Ok(Self {
            shape,
            scale,
            core: GammaCore::new(k, theta),
        })
    }

    /// Shape `k`.
    #[must_use]
    pub fn shape(&self) -> T {
        self.shape
    }

    /// Scale `theta`.
    #[must_use]
    pub fn scale(&self) -> T {
        self.scale
    }
}

continuous_via_core!(Gamma);

/// Chi-square distribution with `nu` degrees of freedom: a gamma
/// distribution with shape `nu / 2` and scale 2.
///
/// ```
/// use tyche_core::{ChiSquared, ContinuousDistribution};
///
/// let chi_square = ChiSquared::new(3.0_f64).unwrap();
/// assert!((chi_square.quantile(0.95) - 7.814_727_903_251_178).abs() < 1e-14);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChiSquared<T> {
    degrees_of_freedom: T,
    core: GammaCore,
}

impl<T: RealField> ChiSquared<T> {
    /// Chi-square distribution with `degrees_of_freedom` degrees of freedom.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite `nu`,
    /// [`DistributionError::NotPositive`] for `nu <= 0`, and
    /// [`DistributionError::Subnormal`] for `nu` below the normal range.
    pub fn new(degrees_of_freedom: T) -> Result<Self, DistributionError> {
        let nu = shape_parameter(degrees_of_freedom.to_f64(), "degrees_of_freedom")?;
        Ok(Self {
            degrees_of_freedom,
            core: GammaCore::new(0.5 * nu, 2.0),
        })
    }

    /// Degrees of freedom `nu`.
    #[must_use]
    pub fn degrees_of_freedom(&self) -> T {
        self.degrees_of_freedom
    }
}

continuous_via_core!(ChiSquared);

/// `k + 1` in binary64 (exact for `k < 2^53`).
#[inline]
pub(crate) fn successor(k: u64) -> f64 {
    #[expect(
        clippy::cast_precision_loss,
        reason = "counts above 2^53 are documented as rounded"
    )]
    let k = k as f64;
    k + 1.0
}

/// A nonnegative binary64 starting point for a discrete quantile search,
/// saturating at `u64::MAX`; NaN gives 0.
#[inline]
pub(crate) fn guess(value: f64) -> u64 {
    if value.is_nan() || value <= 0.0 {
        0
    } else {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a saturating cast of a nonnegative estimate"
        )]
        let k = value as u64;
        k
    }
}

/// Cornish-Fisher estimate `mu + sigma (z + skew (z^2 - 1) / 6)` of a
/// quantile with standard-normal deviate `z`.
#[inline]
pub(crate) fn cornish_fisher(mean: f64, deviation: f64, skew: f64, z: f64) -> f64 {
    let z = z.clamp(-40.0, 40.0);
    mean + deviation * (z + skew * (z * z - 1.0) / 6.0)
}

/// Binary64 core of [`Poisson`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PoissonCore {
    mean: f64,
}

impl PoissonCore {
    pub(crate) fn pmf(self, k: u64) -> f64 {
        <f64 as FloatElement>::gamma_p_derivative(successor(k), self.mean)
    }

    pub(crate) fn ln_pmf(self, k: u64) -> f64 {
        if self.mean == 0.0 {
            return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
        }
        <f64 as FloatElement>::ln_gamma_p_derivative(successor(k), self.mean)
    }

    pub(crate) fn cdf(self, k: u64) -> f64 {
        <f64 as FloatElement>::gamma_q(successor(k), self.mean)
    }

    pub(crate) fn sf(self, k: u64) -> f64 {
        <f64 as FloatElement>::gamma_p(successor(k), self.mean)
    }

    fn start(self, z: f64) -> u64 {
        let deviation = <f64 as NumericElement>::sqrt(self.mean);
        guess(cornish_fisher(self.mean, deviation, 1.0 / deviation, z))
    }

    pub(crate) fn quantile(self, p: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let p = unit(p)?;
        if p == 0.0 || self.mean == 0.0 {
            return Some(0);
        }
        if p == 1.0 {
            return None;
        }
        let z = standard_quantile(p).hi;
        smallest_holding(self.start(z), 0, None, |k| round(self.cdf(k)) >= p)
    }

    pub(crate) fn isf(self, q: f64, round: impl Fn(f64) -> f64) -> Option<u64> {
        let q = unit(q)?;
        if q == 1.0 || self.mean == 0.0 {
            return Some(0);
        }
        if q == 0.0 {
            return None;
        }
        let z = -standard_quantile(q).hi;
        smallest_holding(self.start(z), 0, None, |k| round(self.sf(k)) <= q)
    }

    pub(crate) fn mean(self) -> f64 {
        self.mean
    }

    pub(crate) fn variance(self) -> f64 {
        self.mean
    }
}

/// Poisson distribution with mean `lambda`.
///
/// The mass `e^-lambda lambda^k / k!` is Eunomia's gamma density
/// `gamma_p_derivative(k + 1, lambda)`, its logarithm
/// `ln_gamma_p_derivative`; `P(X <= k) = Q(k + 1, lambda)` and
/// `P(X > k) = P(k + 1, lambda)`. Counts are exact below `2^53`; above,
/// `k + 1` is rounded to binary64.
///
/// ```
/// use tyche_core::{DiscreteDistribution, Poisson};
///
/// let poisson = Poisson::new(3.0_f64).unwrap();
/// assert!((poisson.pmf(2) - 4.5 * (-3.0_f64).exp()).abs() < 1e-16);
/// assert_eq!(poisson.quantile(0.5), Some(3));
/// assert_eq!(poisson.quantile(1.0), None);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Poisson<T> {
    rate: T,
    core: PoissonCore,
}

impl<T: RealField> Poisson<T> {
    /// Poisson distribution with mean `rate` (`rate = 0` is the point mass
    /// at zero).
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite mean, and
    /// [`DistributionError::Negative`] for a negative mean.
    pub fn new(rate: T) -> Result<Self, DistributionError> {
        let lambda = rate.to_f64();
        if !lambda.is_finite() {
            return Err(DistributionError::NonFinite { parameter: "rate" });
        }
        if lambda < 0.0 {
            return Err(DistributionError::Negative { parameter: "rate" });
        }
        Ok(Self {
            rate,
            core: PoissonCore { mean: lambda + 0.0 },
        })
    }

    /// Mean `lambda`.
    #[must_use]
    pub fn rate(&self) -> T {
        self.rate
    }
}

discrete_via_core!(Poisson);
