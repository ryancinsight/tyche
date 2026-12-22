//! Uniform and exponential distributions.

use eunomia::{FloatElement, RealField};

use super::error::{DistributionError, finite, positive};
use super::kernel::{Dw, add, add_f64, div, exp_scaled, frexp, ln_dw, mul_f64, two_prod, two_sum};
use super::{continuous_via_core, unit};

/// Binary64 core of [`Uniform`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct UniformCore {
    low: f64,
    high: f64,
    /// `high - low`, or half of it when the width overflows.
    width: Dw,
    halved: bool,
}

impl UniformCore {
    fn new(low: f64, high: f64) -> Self {
        let full = two_sum(high, -low);
        if full.hi.is_finite() {
            Self {
                low,
                high,
                width: full,
                halved: false,
            }
        } else {
            Self {
                low,
                high,
                width: two_sum(0.5 * high, -0.5 * low),
                halved: true,
            }
        }
    }

    /// `to - from` on the scale of `width`, for `from <= to` in the support.
    fn offset(&self, to: f64, from: f64) -> Dw {
        if self.halved {
            two_sum(0.5 * to, -0.5 * from)
        } else {
            two_sum(to, -from)
        }
    }

    /// `from + sign fraction (high - low)` rounded once, clamped to the
    /// support, for `fraction` in `[0, 1/2]`.
    fn along(&self, from: f64, sign: f64, fraction: f64) -> f64 {
        let mut step = mul_f64(self.width, fraction);
        if self.halved {
            step = Dw {
                hi: 2.0 * step.hi,
                lo: 2.0 * step.lo,
            };
        }
        let sum = two_sum(from, sign * step.hi);
        (sum.hi + (sum.lo + sign * step.lo)).clamp(self.low, self.high)
    }

    pub(crate) fn pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x < self.low || x > self.high {
            0.0
        } else {
            let one = Dw::exact(if self.halved { 0.5 } else { 1.0 });
            div(one, self.width).hi
        }
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x < self.low || x > self.high {
            f64::NEG_INFINITY
        } else {
            let mut ln_width = Dw {
                hi: <f64 as FloatElement>::ln(self.width.hi),
                lo: self.width.lo / self.width.hi,
            };
            if self.halved {
                ln_width = add_f64(ln_width, core::f64::consts::LN_2);
            }
            -(ln_width.hi + ln_width.lo)
        }
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x <= self.low {
            0.0
        } else if x >= self.high {
            1.0
        } else {
            div(self.offset(x, self.low), self.width).hi
        }
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x <= self.low {
            1.0
        } else if x >= self.high {
            0.0
        } else {
            div(self.offset(self.high, x), self.width).hi
        }
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| {
            if p <= 0.5 {
                self.along(self.low, 1.0, p)
            } else {
                self.along(self.high, -1.0, 1.0 - p)
            }
        })
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| {
            if q <= 0.5 {
                self.along(self.high, -1.0, q)
            } else {
                self.along(self.low, 1.0, 1.0 - q)
            }
        })
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn mean(&self) -> Option<f64> {
        Some(0.5 * self.low + 0.5 * self.high)
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn variance(&self) -> Option<f64> {
        let w = self.width.hi;
        Some(if self.halved {
            w * w / 3.0
        } else {
            w * w / 12.0
        })
    }
}

/// Continuous uniform distribution on `[low, high]`.
///
/// The distribution function `(x - low) / (high - low)` is formed from
/// exact differences and rounded once; quantiles are `low + p (high - low)`
/// (from the upper end for `p > 1/2`), rounded once and kept in the support.
///
/// ```
/// use tyche_core::{ContinuousDistribution, Uniform};
///
/// let uniform = Uniform::new(-1.0_f64, 3.0).unwrap();
/// assert_eq!(uniform.pdf(0.0), 0.25);
/// assert_eq!(uniform.cdf(0.0), 0.25);
/// assert_eq!(uniform.quantile(0.75), 2.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Uniform<T> {
    low: T,
    high: T,
    core: UniformCore,
}

impl<T: RealField> Uniform<T> {
    /// Uniform distribution on `[low, high]`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite end, and
    /// [`DistributionError::EmptyInterval`] unless `low < high`.
    pub fn new(low: T, high: T) -> Result<Self, DistributionError> {
        let a = finite(low.to_f64(), "low")?;
        let b = finite(high.to_f64(), "high")?;
        if a >= b {
            return Err(DistributionError::EmptyInterval);
        }
        Ok(Self {
            low,
            high,
            core: UniformCore::new(a, b),
        })
    }

    /// Lower end of the support.
    #[must_use]
    pub fn low(&self) -> T {
        self.low
    }

    /// Upper end of the support.
    #[must_use]
    pub fn high(&self) -> T {
        self.high
    }
}

continuous_via_core!(Uniform);

/// Binary64 core of [`Exponential`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ExponentialCore {
    rate: f64,
    rate_mantissa: f64,
    rate_exponent: i32,
}

impl ExponentialCore {
    fn new(rate: f64) -> Self {
        let (rate_mantissa, rate_exponent) = frexp(rate);
        Self {
            rate,
            rate_mantissa,
            rate_exponent,
        }
    }

    pub(crate) fn pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x < 0.0 || x == f64::INFINITY {
            0.0
        } else {
            exp_scaled(
                two_prod(x, self.rate).neg(),
                self.rate_mantissa,
                self.rate_exponent,
            )
        }
    }

    pub(crate) fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x < 0.0 || x == f64::INFINITY {
            f64::NEG_INFINITY
        } else {
            let y = two_prod(x, self.rate);
            let sum = add(y.neg(), ln_dw(self.rate));
            sum.hi + sum.lo
        }
    }

    pub(crate) fn cdf(&self, x: f64) -> f64 {
        if x.is_nan() {
            return f64::NAN;
        }
        if x <= 0.0 {
            return 0.0;
        }
        let y = two_prod(x, self.rate);
        if !y.hi.is_finite() {
            return 1.0;
        }
        // 1 - e^-(y_hi + y_lo) = -expm1(-y_hi) + e^-y_hi y_lo.
        -<f64 as FloatElement>::exp_m1(-y.hi) + <f64 as FloatElement>::exp(-y.hi) * y.lo
    }

    pub(crate) fn sf(&self, x: f64) -> f64 {
        if x.is_nan() {
            f64::NAN
        } else if x <= 0.0 {
            1.0
        } else {
            exp_scaled(two_prod(x, self.rate).neg(), 1.0, 0)
        }
    }

    pub(crate) fn quantile(&self, p: f64) -> f64 {
        unit(p).map_or(f64::NAN, |p| {
            -<f64 as FloatElement>::ln_1p(-p) / self.rate + 0.0
        })
    }

    pub(crate) fn isf(&self, q: f64) -> f64 {
        unit(q).map_or(f64::NAN, |q| {
            -<f64 as FloatElement>::ln(q) / self.rate + 0.0
        })
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn mean(&self) -> Option<f64> {
        Some(1.0 / self.rate)
    }

    #[expect(
        clippy::unnecessary_wraps,
        reason = "the shared core signature; some distributions have no such moment"
    )]
    pub(crate) fn variance(&self) -> Option<f64> {
        Some(1.0 / self.rate / self.rate)
    }
}

/// Exponential distribution with rate `lambda` (mean `1 / lambda`).
///
/// `x lambda` is kept exact as a double word, so the tails `e^(-lambda x)`
/// and `1 - e^(-lambda x)` are rounded about once at any `x`.
///
/// ```
/// use tyche_core::{ContinuousDistribution, Exponential};
///
/// let exponential = Exponential::new(2.0_f64).unwrap();
/// assert_eq!(exponential.pdf(0.0), 2.0);
/// assert!((exponential.sf(1.0) - (-2.0_f64).exp()).abs() < 1e-17);
/// assert!((exponential.quantile(0.5) - core::f64::consts::LN_2 / 2.0).abs() < 1e-16);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Exponential<T> {
    rate: T,
    core: ExponentialCore,
}

impl<T: RealField> Exponential<T> {
    /// Exponential distribution with rate `rate`.
    ///
    /// # Errors
    /// [`DistributionError::NonFinite`] for a NaN or infinite rate, and
    /// [`DistributionError::NotPositive`] for `rate <= 0`.
    pub fn new(rate: T) -> Result<Self, DistributionError> {
        let lambda = positive(rate.to_f64(), "rate")?;
        Ok(Self {
            rate,
            core: ExponentialCore::new(lambda),
        })
    }

    /// Rate `lambda`.
    #[must_use]
    pub fn rate(&self) -> T {
        self.rate
    }
}

continuous_via_core!(Exponential);
