//! Symmetric marginal intervals with reusable factors.

use super::{Combined, Degrees, GumError};
use crate::{ContinuousDistribution, Normal, StudentT};
use eunomia::RealField;

/// Expanded uncertainty for one output. Reuse when only the center changes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coverage<Q> {
    /// Requested central probability.
    pub probability: f64,
    /// Degrees used for this factor.
    pub degrees: Degrees,
    /// Dimensionless coverage factor.
    pub factor: f64,
    /// Expanded uncertainty in output units.
    pub expanded: Q,
}

/// Equal-tail first-order coverage limits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval<Q> {
    /// Estimate minus expanded uncertainty.
    pub lower: Q,
    /// Estimate plus expanded uncertainty.
    pub upper: Q,
}

/// One caller-owned entry keyed by exact degrees and central probability.
/// Only a dimensionless quantile is reusable. Every call computes a new
/// expanded uncertainty from the current output. No locks or heap storage.
#[derive(Debug, Default)]
pub struct FactorCache {
    last: Option<(Degrees, u64, f64)>,
}

impl FactorCache {
    fn factor(&mut self, degrees: Degrees, probability: f64) -> Result<f64, GumError> {
        let key = probability.to_bits();
        if let Some((nu, p, k)) = self.last
            && nu == degrees
            && p == key
        {
            return Ok(k);
        }
        let tail = (1.0 - probability) * 0.5;
        if tail >= 0.5 {
            return Err(GumError::Range);
        }
        let factor = match degrees {
            Degrees::Finite(nu) => StudentT::new(nu).map_err(|_| GumError::Range)?.isf(tail),
            Degrees::Infinite => Normal::new(0.0, 1.0)
                .map_err(|_| GumError::Range)?
                .isf(tail),
            Degrees::Unknown => return Err(GumError::InconsistentModel),
        };
        if !factor.is_finite() || factor <= 0.0 {
            return Err(GumError::Range);
        }
        self.last = Some((degrees, key, factor));
        Ok(factor)
    }
}

impl<T: RealField> Combined<T> {
    /// Approximate central coverage for an approximately normal, locally
    /// linear output (JCGM 100 Annex G). Uses fractional degrees directly.
    /// Evaluate the upper tail (1−p)/2 to avoid rounding (1+p)/2 to 1.
    ///
    /// The example uses independent, output-equivalent components in Pa.
    /// ```
    /// use tyche_core::uncertainty::gum::{Degrees, Dependence, Evaluation, Source, propagate};
    /// let sources = [
    ///     Source { id: "repeatability", standard: 10_000.0_f64,
    ///         evaluation: Evaluation::TypeA, degrees: Degrees::Finite(9.0) },
    ///     Source { id: "calibration", standard: 20_000.0,
    ///         evaluation: Evaluation::TypeB, degrees: Degrees::Finite(24.0) },
    /// ];
    /// let [u] = propagate(&sources, &[[1.0, -1.0]], Dependence::Independent)?.outputs;
    /// let c = u.coverage(0.95)?;
    /// let limits = c.interval(1_000_000.0)?;
    /// assert!((limits.upper - 1_045_539.276_37).abs() < 0.001);
    /// # Ok::<(), tyche_core::uncertainty::gum::GumError>(())
    /// ```
    ///
    /// # Errors
    /// Invalid probability, unavailable degrees or unresolved factor or width.
    pub fn coverage(&self, probability: f64) -> Result<Coverage<T>, GumError> {
        self.coverage_cached(probability, &mut FactorCache::default())
    }

    /// As [`Self::coverage`] with an explicitly reusable quantile.
    ///
    /// # Errors
    /// Same checks as [`Self::coverage`], including on cache hits.
    pub fn coverage_cached(
        &self,
        probability: f64,
        cache: &mut FactorCache,
    ) -> Result<Coverage<T>, GumError> {
        if !(probability > 0.0 && probability < 1.0) {
            return Err(GumError::Probability);
        }
        let degrees = self.degrees()?;
        let factor = cache.factor(degrees, probability)?;
        let expanded = T::from_f64(self.standard.to_f64() * factor);
        if !expanded.is_finite() || expanded <= T::ZERO {
            return Err(GumError::Range);
        }
        Ok(Coverage {
            probability,
            degrees,
            factor,
            expanded,
        })
    }
}
impl<T: RealField> Coverage<T> {
    /// Center this interval on a finite estimate in the same output units.
    ///
    /// # Errors
    /// Rejects overflow, nonfinite inputs and endpoints rounded to the center.
    pub fn interval(&self, estimate: T) -> Result<Interval<T>, GumError> {
        let lower = estimate - self.expanded;
        let upper = estimate + self.expanded;
        if !(lower.is_finite() && upper.is_finite() && lower < estimate && estimate < upper) {
            return Err(GumError::Range);
        }
        Ok(Interval { lower, upper })
    }
}
