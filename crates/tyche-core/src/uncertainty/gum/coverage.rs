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
    // Positive normal finite degrees and infinity have distinct keys.
    // Zero probability marks an empty slot and is rejected before lookup.
    nu: u64,
    probability: u64,
    factor: f64,
}

impl FactorCache {
    #[inline]
    fn lookup<const K: usize>(
        entries: &mut [Self; K],
        degrees: Degrees,
        probability: f64,
    ) -> Result<f64, GumError> {
        if K == 0 {
            return Self::quantile(degrees, probability);
        }
        let nu = match degrees {
            Degrees::Finite(v) => v.to_bits(),
            Degrees::Infinite => f64::INFINITY.to_bits(),
            Degrees::Unknown => return Err(GumError::InconsistentModel),
        };
        let key = probability.to_bits();
        for entry in &*entries {
            if entry.nu == nu && entry.probability == key {
                return Ok(entry.factor);
            }
        }
        let factor = Self::quantile(degrees, probability)?;
        entries.rotate_right(1);
        entries[0] = Self {
            nu,
            probability: key,
            factor,
        };
        Ok(factor)
    }

    // Keep inversion out of the const-generic lookup and its hot path.
    #[inline(never)]
    fn quantile(degrees: Degrees, probability: f64) -> Result<f64, GumError> {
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
    #[inline]
    pub fn coverage(&self, probability: f64) -> Result<Coverage<T>, GumError> {
        self.coverage_cached_in(probability, &mut [])
    }

    /// As [`Self::coverage`] with an explicitly reusable quantile.
    ///
    /// # Errors
    /// Same checks as [`Self::coverage`], including on cache hits.
    #[inline]
    pub fn coverage_cached(
        &self,
        probability: f64,
        cache: &mut FactorCache,
    ) -> Result<Coverage<T>, GumError> {
        self.coverage_cached_in(probability, core::array::from_mut(cache))
    }

    /// Cache up to K distinct (degrees, probability) pairs, newest insertion
    /// first. Use a small caller-owned array for alternating confidence
    /// levels or outputs. Hits leave the slots untouched. Misses evict
    /// the earliest insertion. Worst-case work is O(K). An empty array
    /// disables caching. Only the dimensionless factor is shared.
    ///
    /// # Errors
    /// As [`Self::coverage`]. A failed quantile never evicts an entry.
    #[inline]
    pub fn coverage_cached_in<const K: usize>(
        &self,
        probability: f64,
        entries: &mut [FactorCache; K],
    ) -> Result<Coverage<T>, GumError> {
        if !(probability > 0.0 && probability < 1.0) {
            return Err(GumError::Probability);
        }
        let degrees = self.degrees()?;
        let factor = FactorCache::lookup(entries, degrees, probability)?;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_cache_hits_are_read_only_and_invalid_quantiles_preserve_slots() {
        let mut slots: [FactorCache; 2] = Default::default();
        let d = Degrees::Finite(8.);
        let keys = |a: &[FactorCache; 2]| [a[0].probability, a[1].probability];
        let a = 0.95_f64;
        let b = a.next_up();
        let c = 0.99_f64;
        for p in [a, b, a] {
            FactorCache::lookup(&mut slots, d, p).expect("factor");
        }
        assert_eq!(keys(&slots), [b.to_bits(), a.to_bits()]);
        assert_eq!(
            FactorCache::lookup(&mut slots, d, f64::MIN_POSITIVE),
            Err(GumError::Range)
        );
        assert_eq!(keys(&slots), [b.to_bits(), a.to_bits()]);
        FactorCache::lookup(&mut slots, d, c).expect("factor");
        assert_eq!(keys(&slots), [c.to_bits(), b.to_bits()]);
    }
}
