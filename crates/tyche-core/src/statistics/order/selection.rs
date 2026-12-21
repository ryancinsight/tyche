//! Validated mutable views that select order statistics in place.

use core::{cmp::Ordering, num::NonZeroU64};
use eunomia::RealField;

use super::OrderError;
use super::probability::{EmpiricalProbability, LinearQuantileProbability, UnitProbability};

/// Nonempty finite observations borrowed for in-place order selection.
///
/// Construction validates in O(n) time before any mutation. Queries partition
/// the borrowed slice without a full sort or heap allocation. Each query is
/// O(n); k separate queries are O(k*n), not O(n) for arbitrary k. The batch
/// floor-rank query reuses increasing-rank suffixes. Ties are numerically
/// equivalent and their relative order, including signed zeros, is unspecified.
#[derive(Debug)]
pub struct SelectionSample<'a, T> {
    values: &'a mut [T],
}

impl<'a, T: RealField> SelectionSample<'a, T> {
    /// Validate and borrow observations without sorting them.
    ///
    /// # Errors
    /// Rejects empty or nonfinite input. An error leaves all observations in
    /// their original order; no observations are silently discarded.
    pub fn new(values: &'a mut [T]) -> Result<Self, OrderError> {
        if values.is_empty() {
            return Err(OrderError::Empty);
        }
        for (index, value) in values.iter().enumerate() {
            if !value.is_finite() {
                return Err(OrderError::NonFinite { index });
            }
        }
        Ok(Self { values })
    }

    /// Select an empirical inverse-CDF quantile (Hyndman-Fan type 1).
    pub fn empirical_quantile(&mut self, probability: EmpiricalProbability) -> T {
        self.select(probability.index(self.values.len()))
    }

    /// Select zero-based rank `min(floor(n*p), n-1)` using an exact rational p.
    pub fn floor_rank_quantile(&mut self, probability: EmpiricalProbability) -> T {
        self.select(probability.floor_index(self.values.len()))
    }

    /// Select a batch of legacy floor ranks, returning results in request order.
    ///
    /// A request with a larger rank selects only the suffix after the preceding
    /// selected rank; repeated ranks reuse that value. A decreasing rank starts
    /// a fresh selection. This is O(k*n) in the general case, O(n) for a fixed
    /// number of quantiles, and uses O(k) caller-owned result storage with no
    /// heap allocation. An empty request array makes no changes.
    pub fn floor_rank_quantiles<const N: usize>(
        &mut self,
        probabilities: [EmpiricalProbability; N],
    ) -> [T; N] {
        let mut output = [T::ZERO; N];
        let mut previous: Option<(usize, T)> = None;
        for (result, probability) in output.iter_mut().zip(probabilities) {
            let index = probability.floor_index(self.values.len());
            let start = match previous {
                Some((previous_index, value)) if index == previous_index => {
                    *result = value;
                    continue;
                }
                Some((previous_index, _)) if index > previous_index => previous_index + 1,
                _ => 0,
            };
            let (_, selected, _) =
                self.values[start..].select_nth_unstable_by(index - start, compare_finite);
            *result = *selected;
            previous = Some((index, *selected));
        }
        output
    }

    /// Type-7 quantile using an exact rational probability (0.7.0 API).
    pub fn linear_quantile(&mut self, probability: EmpiricalProbability) -> T {
        self.linear_quantile_with(probability)
    }

    /// Type-7 quantile using a checked binary64 probability (0.7.0 API).
    #[deprecated(
        since = "0.7.5",
        note = "use `linear_quantile_with`, which takes `UnitProbability` or `EmpiricalProbability`; removed in 0.8.0"
    )]
    pub fn linear_quantile_f64(&mut self, probability: UnitProbability) -> T {
        self.linear_quantile_with(probability)
    }

    /// Select the adjacent observations of a type-7 quantile.
    ///
    /// The probability's type fixes the rank contract exactly as for
    /// [`SortedSample::linear_quantile_with`](super::SortedSample::linear_quantile_with):
    /// an [`EmpiricalProbability`] rank is exact and a
    /// [`UnitProbability`](super::UnitProbability) rank is rounded in binary64.
    /// Only the needed order statistics are selected; no full sort is performed.
    pub fn linear_quantile_with<P: LinearQuantileProbability>(&mut self, probability: P) -> T {
        let (index, weight) = probability.linear_rank(self.values.len());
        let lower = self.select(index);
        match weight {
            None => lower,
            Some(weight) => weight.interpolate(lower, self.next_after_selected(index)),
        }
    }

    /// Conventional sample median, interpolating the middle pair for even n.
    pub fn median(&mut self) -> T {
        let probability = EmpiricalProbability {
            numerator: 1,
            denominator: NonZeroU64::MIN.saturating_add(1),
        };
        self.linear_quantile_with(probability)
    }

    fn select(&mut self, index: usize) -> T {
        let (_, selected, _) = self.values.select_nth_unstable_by(index, compare_finite);
        *selected
    }

    fn next_after_selected(&self, index: usize) -> T {
        self.values[index + 1..]
            .iter()
            .copied()
            .reduce(|left, right| if left < right { left } else { right })
            .expect("fractional rank has a successor")
    }
}

/// Select floor-rank quantiles in request order without a sort or allocation.
///
/// Retains the 0.6.1 public entry point and delegates to [`SelectionSample`].
/// Validation precedes mutation, increasing ranks reuse the remaining
/// partition, and repeated ranks reuse their selected observation.
/// O(N * `values.len()`) worst-case work for N requests.
///
/// # Errors
/// Empty or nonfinite input is rejected before mutation.
pub fn floor_quantiles_in_place<T: RealField, const N: usize>(
    values: &mut [T],
    probabilities: [EmpiricalProbability; N],
) -> Result<[T; N], OrderError> {
    Ok(SelectionSample::new(values)?.floor_rank_quantiles(probabilities))
}

fn compare_finite<T: RealField>(left: &T, right: &T) -> Ordering {
    if left < right {
        Ordering::Less
    } else if left > right {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}
