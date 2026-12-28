//! Sampling for validated analytic laws. Work in binary64 like the analytic
//! core. Only the final result is rounded to the caller's precision.

use super::{SampleStream, ziggurat::Words};
use crate::sampling::counter::{
    BetaDraw, ChiDraw, ExpInverse, GammaDraw, StudentDraw, UniformInverse,
};
use crate::{
    Beta, ChiSquared, ContinuousDistribution, Counter, Exponential, Gamma, SampleScalar, Seed,
    StreamAlgorithm, StreamDomain, StudentT, Uniform,
};
use eunomia::{FloatElement, NumericElement};

fn ln(x: f64) -> f64 {
    <f64 as FloatElement>::ln(x)
}
fn exp(x: f64) -> f64 {
    <f64 as FloatElement>::exp(x)
}
fn sqrt(x: f64) -> f64 {
    <f64 as NumericElement>::sqrt(x)
}

// G(k) = base * exp(log_u/k). Keep the small-shape boost separate so a
// scale, a ratio or a square root can rescue an underflowed variate.
struct GammaParts {
    base: f64,
    log_u: f64,
    shape: f64,
}

impl GammaParts {
    fn scaled(&self, scale: f64) -> f64 {
        if self.log_u == 0.0 {
            self.base * scale
        } else {
            exp(ln(self.base) + ln(scale) + self.log_u / self.shape)
        }
    }

    fn fraction(&self, other: &Self) -> f64 {
        if self.log_u == 0.0 && other.log_u == 0.0 {
            let max = self.base.max(other.base);
            return (self.base / max) / (self.base / max + other.base / max);
        }
        // Form log(other/self) before exponentiating. In particular, if both
        // boosts are below the binary64 range this avoids (-inf)-(-inf).
        let k = self.shape.min(other.shape);
        let delta = (other.log_u * (k / other.shape) - self.log_u * (k / self.shape)) / k;
        let log_ratio = ln(other.base) - ln(self.base) + delta;
        if log_ratio > 0.0 {
            let ratio = exp(-log_ratio);
            ratio / (1.0 + ratio)
        } else {
            1.0 / (1.0 + exp(log_ratio))
        }
    }
}

impl<D: StreamDomain, A: StreamAlgorithm> Words<D, A> {
    // Marsaglia & Tsang (2000), shape boost for k < 1, then squeeze
    // followed by the exact log acceptance test. All rejections stay local.
    fn gamma(&mut self, shape: f64) -> GammaParts {
        let d = if shape < 1.0 {
            shape + 2.0 / 3.0
        } else {
            shape - 1.0 / 3.0
        };
        let factor = 1.0 / (3.0 * sqrt(d));
        loop {
            let x = self.normal();
            let t = x * factor;
            if t <= -1.0 {
                continue;
            }
            let cube = (1.0 + t) * (1.0 + t) * (1.0 + t);
            let uniform = self.open();
            if uniform < 1.0 - 0.0331 * x * x * x * x || ln(uniform) < log_accept(d, t, x) {
                let log_u = if shape < 1.0 { ln(self.open()) } else { 0.0 };
                return GammaParts {
                    base: d * cube,
                    log_u,
                    shape,
                };
            }
        }
    }
}

fn log_accept(d: f64, t: f64, x: f64) -> f64 {
    // Expand 3 log(1+t) - 3t - 3t² - t³ + x²/(2d) near zero.
    // The linear, quadratic and cubic terms cancel analytically.
    if t.abs() < 0.0001 {
        -d * t * t * t * t * (0.75 - t * (0.6 - 0.5 * t))
    } else {
        0.5 * x * x + d * (3.0 * <f64 as FloatElement>::ln_1p(t) - t * (3.0 + t * (3.0 + t)))
    }
}

macro_rules! stream {
    () => {
        /// Stream [`Self::sample_at`] over consecutive samples at fixed draw.
        pub fn stream<A: StreamAlgorithm>(
            &self,
            seed: Seed,
            first: u64,
            draw: u64,
        ) -> SampleStream<impl Fn(u64) -> T> {
            SampleStream::new(first, move |i| self.sample_at::<A>(seed, i, draw))
        }
    };
}

impl<T: SampleScalar> Uniform<T> {
    /// Invert the uniform CDF, including intervals whose width overflows.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        self.quantile(Counter::<UniformInverse, A>::unit(seed, sample, draw))
    }

    stream!();
}

impl<T: SampleScalar> Exponential<T> {
    /// Invert the survival function using an open uniform.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        T::from_f64(
            -ln(Counter::<ExpInverse, A>::open_unit(seed, sample, draw)) / self.rate().to_f64(),
        )
    }

    stream!();
}

impl<T: SampleScalar> Gamma<T> {
    /// Marsaglia–Tsang with the validated shape and scale.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        T::from_f64(
            Words::<GammaDraw, A>::new(seed, sample, draw)
                .gamma(self.shape().to_f64())
                .scaled(self.scale().to_f64()),
        )
    }

    stream!();
}

impl<T: SampleScalar> ChiSquared<T> {
    /// Draw a gamma with half the degrees of freedom and scale two.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        T::from_f64(
            Words::<ChiDraw, A>::new(seed, sample, draw)
                .gamma(0.5 * self.degrees_of_freedom().to_f64())
                .scaled(2.0),
        )
    }

    stream!();
}

impl<T: SampleScalar> Beta<T> {
    /// Draw the fraction X/(X+Y) from two unit-scale gamma variates.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        let mut words = Words::<BetaDraw, A>::new(seed, sample, draw);
        let x = words.gamma(self.alpha().to_f64());
        let y = words.gamma(self.beta().to_f64());
        T::from_f64(x.fraction(&y))
    }

    stream!();
}

impl<T: SampleScalar> StudentT<T> {
    /// Divide a normal by the square root of a normalized chi-square.
    #[must_use]
    pub fn sample_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        let mut words = Words::<StudentDraw, A>::new(seed, sample, draw);
        let k = 0.5 * self.degrees_of_freedom().to_f64();
        let z = words.normal();
        let g = words.gamma(k);
        if g.log_u == 0.0 || z == 0.0 {
            return T::from_f64(z * sqrt(k / g.base));
        }
        // Compute half the log boost before dividing by the small shape.
        let magnitude = exp(ln(z.abs()) + 0.5 * (ln(k) - ln(g.base)) - (0.5 * g.log_u) / k);
        T::from_f64(if z < 0.0 { -magnitude } else { magnitude })
    }

    stream!();
}
