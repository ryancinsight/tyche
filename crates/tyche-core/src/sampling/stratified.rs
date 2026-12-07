//! Fixed-stratum, count-preserving bootstrap of grouped observations.

use core::{fmt, marker::PhantomData, num::NonZeroUsize};

use super::counter::{BootstrapIndex, bounded_index};
use super::{Seed, StreamAlgorithm};

/// Resample independently within each contiguous stratum, with replacement.
///
/// The source rows must be grouped in the supplied stratum order. Each
/// stratum contributes its original number of observations. The caller
/// determines whether exchangeability within strata is scientifically valid.
/// This design does not correct for survey weights or dependence within strata.
///
/// Draw addresses are global output ordinals, not restarted per stratum.
/// A single stratum replays ordinary bootstrap of the same population size.
/// Record stratum sizes, order, seed, replicate and stream version; sharing a
/// seed with other designs does not establish statistical independence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub struct StratifiedBootstrap<'a, A> {
    sizes: &'a [NonZeroUsize],
    total: usize,
    algorithm: PhantomData<A>,
}

impl<'a, A: StreamAlgorithm> StratifiedBootstrap<'a, A> {
    /// Validate borrowed positive stratum sizes without allocating.
    ///
    /// # Errors
    /// Rejects an empty stratum list or a total exceeding the host or counter
    /// address range.
    pub fn new(sizes: &'a [NonZeroUsize]) -> Result<Self, StratifiedError> {
        if sizes.is_empty() {
            return Err(StratifiedError::EmptyStrata);
        }
        let total = sizes.iter().try_fold(0_usize, |sum, size| {
            sum.checked_add(size.get())
                .ok_or(StratifiedError::SizeOverflow)
        })?;
        u64::try_from(total).map_err(|_| StratifiedError::SizeOverflow)?;
        Ok(Self {
            sizes,
            total,
            algorithm: PhantomData,
        })
    }

    /// Borrowed stratum sizes in replay order.
    #[must_use]
    pub const fn stratum_sizes(self) -> &'a [NonZeroUsize] {
        self.sizes
    }

    /// Number of source rows and indices in each count-preserving resample.
    #[must_use]
    pub const fn population_size(self) -> usize {
        self.total
    }

    /// Fill global source-row indices into caller-owned storage.
    ///
    /// # Errors
    /// Rejects an incorrect output length before modifying any index.
    pub fn fill_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), StratifiedError> {
        if output.len() != self.total {
            return Err(StratifiedError::OutputLength {
                expected: self.total,
                actual: output.len(),
            });
        }
        let mut offset = 0;
        let mut draws = 0..u64::MAX;
        for &size in self.sizes {
            let end = offset + size.get();
            for (slot, draw) in output[offset..end].iter_mut().zip(&mut draws) {
                *slot = offset + bounded_index::<BootstrapIndex, A>(seed, replicate, draw, size);
            }
            offset = end;
        }
        Ok(())
    }
}

/// Invalid stratified bootstrap design or output shape.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StratifiedError {
    /// No strata were supplied.
    EmptyStrata,
    /// Total population size exceeds the host or counter address range.
    SizeOverflow,
    /// Caller-owned output length differs from the population size.
    OutputLength {
        /// Required output length.
        expected: usize,
        /// Supplied output length.
        actual: usize,
    },
}

impl fmt::Display for StratifiedError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyStrata => formatter.write_str("stratified bootstrap requires strata"),
            Self::SizeOverflow => formatter.write_str("stratified population size overflows"),
            Self::OutputLength { expected, actual } => write!(
                formatter,
                "stratified output length {actual} does not match {expected}"
            ),
        }
    }
}

impl core::error::Error for StratifiedError {}
