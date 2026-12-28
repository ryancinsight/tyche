//! Checked contiguous sample ranges shared by all distribution samplers.

use super::{
    Categorical, CategoryIndex, DiscreteImportance, ImportanceSample, WeightedCategorical,
};
use crate::{SampleScalar, Seed, StreamAlgorithm};

/// A nonempty fill would cross the final sample address.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct StreamExhausted;

impl core::fmt::Display for StreamExhausted {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("sample range exceeds u64 addresses")
    }
}
impl core::error::Error for StreamExhausted {}

/// A cursor over independent sample addresses with a fixed seed and draw.
/// The sampler is stored inline. There is no allocation or shared mutable state.
#[must_use]
pub struct SampleStream<F> {
    next: Option<u64>,
    sample: F,
}

impl<F> SampleStream<F> {
    pub(super) const fn new(first: u64, sample: F) -> Self {
        Self {
            next: Some(first),
            sample,
        }
    }

    /// Next sample address, or `None` after processing `u64::MAX`.
    #[must_use]
    pub const fn position(&self) -> Option<u64> {
        self.next
    }

    /// Fill consecutive sample addresses in caller storage. Empty fills always succeed.
    ///
    /// # Errors
    /// Returns [`StreamExhausted`] before touching the output or cursor if the
    /// entire range cannot be represented.
    pub fn fill_slice<T>(&mut self, output: &mut [T]) -> Result<(), StreamExhausted>
    where
        F: Fn(u64) -> T,
    {
        if output.is_empty() {
            return Ok(());
        }
        let first = self.next.ok_or(StreamExhausted)?;
        let offset = u64::try_from(output.len() - 1).map_err(|_| StreamExhausted)?;
        let last = first.checked_add(offset).ok_or(StreamExhausted)?;
        for (i, slot) in output.iter_mut().enumerate() {
            // Range checked once above, including the final u64 address.
            *slot = (self.sample)(first.wrapping_add(i as u64));
        }
        self.next = last.checked_add(1);
        Ok(())
    }
}

impl<A: StreamAlgorithm> Categorical<A> {
    /// Stream [`Self::at`] over consecutive category selection addresses.
    pub fn stream(self, seed: Seed, first: u64) -> SampleStream<impl Fn(u64) -> CategoryIndex> {
        SampleStream::new(first, move |i| self.at(seed, i))
    }
}

impl<T: SampleScalar, A: StreamAlgorithm> WeightedCategorical<'_, T, A> {
    /// Stream [`Self::at`] without copying the weights.
    pub fn stream(&self, seed: Seed, first: u64) -> SampleStream<impl Fn(u64) -> CategoryIndex> {
        SampleStream::new(first, move |i| self.at(seed, i))
    }
}

impl<T: SampleScalar, A: StreamAlgorithm> DiscreteImportance<'_, T, A> {
    /// Stream [`Self::at`] without copying the target or proposal.
    pub fn stream(
        &self,
        seed: Seed,
        first: u64,
    ) -> SampleStream<impl Fn(u64) -> ImportanceSample<T>> {
        SampleStream::new(first, move |i| self.at(seed, i))
    }
}
