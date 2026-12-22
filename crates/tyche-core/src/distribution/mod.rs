//! Scalar probability distributions: densities, distribution functions,
//! survival functions and their inverses.
//!
//! Each distribution is a validated parameter value: its constructor
//! returns [`DistributionError`] for a parameter that is NaN, infinite or
//! out of range, so evaluation never fails. Continuous distributions
//! implement [`ContinuousDistribution`] and discrete ones
//! [`DiscreteDistribution`]; both traits are sealed.
//!
//! | Distribution | Parameters | Support |
//! | --- | --- | --- |
//! | [`Normal`] | location `mu`, scale `sigma > 0` | real line |
//! | [`Uniform`] | `low < high` | `[low, high]` |
//! | [`Exponential`] | rate `lambda > 0` (density `lambda e^(-lambda x)`) | `x >= 0` |
//! | [`Gamma`] | shape `k > 0` (at most `2^46` unless `theta` is a power of two), scale `theta > 0` (density `x^(k-1) e^(-x/theta) / (Gamma(k) theta^k)`) | `x >= 0` |
//! | [`ChiSquared`] | degrees of freedom `nu > 0` | `x >= 0` |
//! | [`Beta`] | `alpha > 0`, `beta > 0` | `[0, 1]` |
//! | [`StudentT`] | degrees of freedom `nu > 0` | real line |
//! | [`FisherF`] | degrees of freedom `d1, d2` in `(0, 2^46]` | `x >= 0` |
//! | [`Bernoulli`] | success probability `p` in `[0, 1]` | `{0, 1}` |
//! | [`Binomial`] | trials `n < 2^53`, probability `p` in `[0, 1]` | `{0, ..., n}` |
//! | [`Poisson`] | mean `lambda >= 0` | `{0, 1, ...}` |
//!
//! # Evaluation policy
//!
//! - Every function evaluates in binary64 and rounds once to the scalar `T`.
//! - A NaN argument gives NaN (a discrete quantile gives `None`).
//! - Arguments outside the support give the limits there: density 0 and
//!   log-density `-inf`; distribution function 0 below the support and 1
//!   above it, survival function the reverse. A density that is unbounded
//!   at a support endpoint (a gamma shape or beta parameter below 1, an
//!   `F` with `d1 < 2`) is `+inf` there.
//! - The survival function is computed directly, never as `1 -` the
//!   distribution function where that would cancel, and the inverse
//!   survival function solves the upper tail. Log-densities stay finite
//!   where the density under- or overflows.
//! - `quantile(p)` and `isf(q)` return NaN for an argument outside `[0, 1]`
//!   or NaN, the lower end of the support at `p = 0` (`q = 1`) and the
//!   upper end at `p = 1` (`q = 0`).
//! - A discrete quantile is the smallest `k` whose computed distribution
//!   function, rounded to `T`, reaches `p` (`isf`: the smallest `k` whose
//!   computed survival function is at most `q`), found by search from a normal approximation
//!   and exact for the computed function: `cdf(k) >= p` and, above the
//!   lower end of the support, `cdf(k - 1) < p`. It is `None` where the
//!   answer is the unbounded upper end of a Poisson support, or beyond
//!   `u64::MAX` (a Poisson mean near `2^64` or more).
//! - `mean` and `variance` are `None` where the moment does not exist or
//!   is infinite (a Student `t` mean for `nu <= 1`, its variance for
//!   `nu <= 2`, an `F` mean for `d2 <= 2` and variance for `d2 <= 4`); a
//!   moment that exists but overflows the scalar is `+inf`.
//!
//! # Accuracy
//!
//! Standardized arguments (`(x - mu) / sigma`, `x / theta`, the beta
//! arguments of the `t` and `F` distributions) are carried as double words
//! and the special function's result is corrected to first order for the
//! low word, so a steep tail does not amplify the rounding of the argument.
//! The special functions are Eunomia's (`erfc`, `erfcx`, `erfc_inv`, the
//! regularized incomplete gamma and beta functions, their inverses and the
//! gamma and beta densities). Measured maxima against mpmath at exact
//! binary64 inputs are stated in the changelog for this release and pinned
//! by `distribution_reference`.

mod beta;
mod elementary;
mod error;
mod gamma;
pub(crate) mod kernel;
pub(crate) mod normal;

pub use beta::{Bernoulli, Beta, Binomial, FisherF, StudentT};
pub use elementary::{Exponential, Uniform};
pub use error::DistributionError;
pub use gamma::{ChiSquared, Gamma, Poisson};
pub use normal::Normal;

use eunomia::RealField;

mod sealed {
    pub trait Sealed {}
}
pub(crate) use sealed::Sealed;

/// A continuous scalar distribution.
///
/// Sealed: implemented by the distributions of this module. See the
/// [module documentation](self) for the evaluation policy.
pub trait ContinuousDistribution<T: RealField>: Sealed {
    /// Probability density at `x`.
    fn pdf(&self, x: T) -> T;
    /// Natural logarithm of the density at `x`; finite wherever the density
    /// is positive, even where the density under- or overflows.
    fn ln_pdf(&self, x: T) -> T;
    /// Distribution function `P(X <= x)`.
    fn cdf(&self, x: T) -> T;
    /// Survival function `P(X > x)`, computed directly.
    fn sf(&self, x: T) -> T;
    /// Quantile: the `x` with `cdf(x) = p`.
    fn quantile(&self, p: T) -> T;
    /// Inverse survival function: the `x` with `sf(x) = q`.
    fn isf(&self, q: T) -> T;
    /// Mean, or `None` where it does not exist or is infinite.
    fn mean(&self) -> Option<T>;
    /// Variance, or `None` where it does not exist or is infinite.
    fn variance(&self) -> Option<T>;
}

/// A discrete distribution on the nonnegative integers.
///
/// Sealed: implemented by the distributions of this module. See the
/// [module documentation](self) for the evaluation policy.
pub trait DiscreteDistribution<T: RealField>: Sealed {
    /// Probability mass `P(X = k)`.
    fn pmf(&self, k: u64) -> T;
    /// Natural logarithm of the mass at `k`; finite wherever the mass is
    /// positive, even where it underflows.
    fn ln_pmf(&self, k: u64) -> T;
    /// Distribution function `P(X <= k)`.
    fn cdf(&self, k: u64) -> T;
    /// Survival function `P(X > k)`, computed directly.
    fn sf(&self, k: u64) -> T;
    /// Smallest `k` with `cdf(k) >= p` for `p < 1`, and the upper end of the
    /// support at `p = 1` (as for a continuous distribution, even where
    /// `cdf` reaches 1 earlier in rounding); `None` for `p` outside
    /// `[0, 1]`, NaN, an unbounded upper end, or an answer beyond
    /// `u64::MAX`.
    fn quantile(&self, p: T) -> Option<u64>;
    /// Smallest `k` with `sf(k) <= q` for `q > 0`, and the upper end of the
    /// support at `q = 0`; `None` for `q` outside `[0, 1]`, NaN, an
    /// unbounded upper end, or an answer beyond `u64::MAX`.
    fn isf(&self, q: T) -> Option<u64>;
    /// Mean.
    fn mean(&self) -> Option<T>;
    /// Variance.
    fn variance(&self) -> Option<T>;
}

/// Validated probability argument: `Some(p)` in `[0, 1]`, `None` otherwise.
#[inline]
pub(crate) fn unit(p: f64) -> Option<f64> {
    (0.0..=1.0).contains(&p).then_some(p)
}

/// Implements the scalar plumbing of [`ContinuousDistribution`]: each method
/// converts to binary64, calls the binary64 core of the same name and rounds
/// once.
macro_rules! continuous_via_core {
    ($name:ident) => {
        impl<T: eunomia::RealField> $crate::distribution::Sealed for $name<T> {}

        impl<T: eunomia::RealField> $crate::distribution::ContinuousDistribution<T> for $name<T> {
            #[inline]
            fn pdf(&self, x: T) -> T {
                T::from_f64(self.core.pdf(eunomia::NumericElement::to_f64(x)))
            }
            #[inline]
            fn ln_pdf(&self, x: T) -> T {
                T::from_f64(self.core.ln_pdf(eunomia::NumericElement::to_f64(x)))
            }
            #[inline]
            fn cdf(&self, x: T) -> T {
                // A first-order correction or a cancelling constant can carry
                // a probability an ulp past [0, 1]; NaN stays NaN.
                T::from_f64(
                    self.core
                        .cdf(eunomia::NumericElement::to_f64(x))
                        .clamp(0.0, 1.0),
                )
            }
            #[inline]
            fn sf(&self, x: T) -> T {
                T::from_f64(
                    self.core
                        .sf(eunomia::NumericElement::to_f64(x))
                        .clamp(0.0, 1.0),
                )
            }
            #[inline]
            fn quantile(&self, p: T) -> T {
                T::from_f64(self.core.quantile(eunomia::NumericElement::to_f64(p)))
            }
            #[inline]
            fn isf(&self, q: T) -> T {
                T::from_f64(self.core.isf(eunomia::NumericElement::to_f64(q)))
            }
            #[inline]
            fn mean(&self) -> Option<T> {
                self.core.mean().map(T::from_f64)
            }
            #[inline]
            fn variance(&self) -> Option<T> {
                self.core.variance().map(T::from_f64)
            }
        }
    };
}
pub(crate) use continuous_via_core;

/// As [`continuous_via_core`], for [`DiscreteDistribution`].
macro_rules! discrete_via_core {
    ($name:ident) => {
        impl<T: eunomia::RealField> $crate::distribution::Sealed for $name<T> {}

        impl<T: eunomia::RealField> $crate::distribution::DiscreteDistribution<T> for $name<T> {
            #[inline]
            fn pmf(&self, k: u64) -> T {
                T::from_f64(self.core.pmf(k))
            }
            #[inline]
            fn ln_pmf(&self, k: u64) -> T {
                T::from_f64(self.core.ln_pmf(k))
            }
            #[inline]
            fn cdf(&self, k: u64) -> T {
                T::from_f64(self.core.cdf(k).clamp(0.0, 1.0))
            }
            #[inline]
            fn sf(&self, k: u64) -> T {
                T::from_f64(self.core.sf(k).clamp(0.0, 1.0))
            }
            #[inline]
            fn quantile(&self, p: T) -> Option<u64> {
                self.core
                    .quantile(eunomia::NumericElement::to_f64(p), |value| {
                        eunomia::NumericElement::to_f64(T::from_f64(value))
                    })
            }
            #[inline]
            fn isf(&self, q: T) -> Option<u64> {
                self.core.isf(eunomia::NumericElement::to_f64(q), |value| {
                    eunomia::NumericElement::to_f64(T::from_f64(value))
                })
            }
            #[inline]
            fn mean(&self) -> Option<T> {
                Some(T::from_f64(self.core.mean()))
            }
            #[inline]
            fn variance(&self) -> Option<T> {
                Some(T::from_f64(self.core.variance()))
            }
        }
    };
}
pub(crate) use discrete_via_core;
