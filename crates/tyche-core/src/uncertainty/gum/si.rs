//! Aequitas boundary for one output with heterogeneous inputs. Each
//! derivative multiplied by its input uncertainty must yield the output
//! dimension. Use differences for uncertainties, never affine offsets.
//!
//! A voltage cannot center a pressure interval.
//! ```compile_fail,E0308
//! use tyche_core::uncertainty::gum::{Coverage, si};
//! use aequitas::systems::si::quantities::{ElectricPotential, Pressure};
//! fn wrong(c: Coverage<Pressure>, v: ElectricPotential) { let _ = si::interval(c, v); }
//! ```
//! A variance cannot replace a standard uncertainty.
//! ```compile_fail,E0308
//! use tyche_core::uncertainty::gum::{Source, si::Effect};
//! use aequitas::systems::si::{dimensions, quantities::{Area, Dimensionless}};
//! fn wrong(s: Source<Area>, g: Dimensionless) {
//!     let _: Effect<f64, dimensions::Length> = Effect::new(s,g);
//! }
//! ```

use super::{Combined, Coverage, Dependence, FactorCache, GumError, Interval, Source, propagate};
use aequitas::{Quantity, dimension::MultiplyDimension};
use core::marker::PhantomData;
use eunomia::RealField;

/// A source paired with a sensitivity, indexed by their product dimension.
#[derive(Debug, Clone, Copy)]
pub struct Effect<'a, T, D> {
    source: Source<'a, T>,
    derivative: T,
    output: PhantomData<D>,
}

impl<'a, T: RealField, D> Effect<'a, T, D> {
    /// Bind the source and derivative. The product dimension is checked
    /// statically and the original unsigned uncertainty is validated later.
    pub fn new<I, G: MultiplyDimension<I, Output = D>>(
        source: Source<'a, Quantity<T, I>>,
        derivative: Quantity<T, G>,
    ) -> Self {
        Self {
            source: Source {
                id: source.id,
                standard: source.standard.into_base(),
                evaluation: source.evaluation,
                degrees: source.degrees,
            },
            derivative: derivative.into_base(),
            output: PhantomData,
        }
    }
}

/// Combine mixed inputs in coherent base units.
///
/// # Errors
/// As [`propagate`].
pub fn combine<T: RealField, D, const N: usize>(
    effects: &[Effect<'_, T, D>; N],
    model: Dependence<'_, T, N>,
) -> Result<Combined<Quantity<T, D>>, GumError> {
    let sources = effects.each_ref().map(|e| e.source);
    let gradient = effects.each_ref().map(|e| e.derivative);
    let [combined] = propagate(&sources, &[gradient], model)?.outputs;
    Ok(Combined {
        standard: Quantity::from_base(combined.standard),
        degrees: combined.degrees,
    })
}

/// Expand in the same dimension as the combined standard uncertainty.
///
/// # Errors
/// As [`Combined::coverage`].
pub fn coverage<T: RealField, D>(
    combined: Combined<Quantity<T, D>>,
    probability: f64,
) -> Result<Coverage<Quantity<T, D>>, GumError> {
    coverage_cached_in(combined, probability, &mut [])
}

/// Expand using a caller-owned cache of dimensionless factors.
///
/// # Errors
/// As [`Combined::coverage_cached`].
pub fn coverage_cached<T: RealField, D>(
    combined: Combined<Quantity<T, D>>,
    probability: f64,
    cache: &mut FactorCache,
) -> Result<Coverage<Quantity<T, D>>, GumError> {
    coverage_cached_in(combined, probability, core::array::from_mut(cache))
}

/// Expand in the output dimension with a bounded caller-owned factor cache.
///
/// # Errors
/// As [`Combined::coverage_cached_in`].
pub fn coverage_cached_in<T: RealField, D, const K: usize>(
    combined: Combined<Quantity<T, D>>,
    probability: f64,
    entries: &mut [FactorCache; K],
) -> Result<Coverage<Quantity<T, D>>, GumError> {
    let raw = Combined {
        standard: combined.standard.into_base(),
        degrees: combined.degrees,
    }
    .coverage_cached_in(probability, entries)?;
    Ok(Coverage {
        probability,
        degrees: raw.degrees,
        factor: raw.factor,
        expanded: Quantity::from_base(raw.expanded),
    })
}

/// Calculate both limits in the estimate's dimension.
///
/// # Errors
/// As [`Coverage::interval`].
pub fn interval<T: RealField, D>(
    coverage: Coverage<Quantity<T, D>>,
    estimate: Quantity<T, D>,
) -> Result<Interval<Quantity<T, D>>, GumError> {
    let raw = Coverage {
        probability: coverage.probability,
        degrees: coverage.degrees,
        factor: coverage.factor,
        expanded: coverage.expanded.into_base(),
    }
    .interval(estimate.into_base())?;
    Ok(Interval {
        lower: Quantity::from_base(raw.lower),
        upper: Quantity::from_base(raw.upper),
    })
}
