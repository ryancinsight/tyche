//! Non-circular moving-block bootstrap over ordered rows.

use core::fmt;

use super::{Bootstrap, BootstrapError, Seed, StreamAlgorithm};

/// Fixed-length non-circular moving-block bootstrap with replacement.
///
/// Select starts uniformly in `0..=N-L` and preserve order within each block.
/// The caller chooses length L and block count. Inference requires an
/// appropriate approximately stationary, weakly dependent series; this design
/// does not guarantee coverage or select a block length automatically.
///
/// Starts reuse the ordinary bootstrap counter schedule with draw denoting
/// block ordinal. Length one replays IID bootstrap exactly. Record design
/// kind, population size, block length/count and stream version; do not assume
/// distinct designs using the same seed are independent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub struct MovingBlockBootstrap<A> {
    starts: Bootstrap<A>,
    block_length: usize,
    output_length: usize,
}

impl<A: StreamAlgorithm> MovingBlockBootstrap<A> {
    /// Construct a design with exactly `block_count * block_length` outputs.
    ///
    /// # Errors
    /// Rejects a zero or oversized block, zero block count, unsupported
    /// counter size or overflowing output length.
    pub fn new(
        population_size: usize,
        block_length: usize,
        block_count: usize,
    ) -> Result<Self, MovingBlockError> {
        if block_length == 0 || block_length > population_size {
            return Err(MovingBlockError::InvalidBlockLength {
                population_size,
                block_length,
            });
        }
        let starts = Bootstrap::new(population_size - block_length + 1, block_count)
            .map_err(MovingBlockError::Design)?;
        let output_length = block_count
            .checked_mul(block_length)
            .ok_or(MovingBlockError::OutputSizeOverflow)?;
        Ok(Self {
            starts,
            block_length,
            output_length,
        })
    }

    /// Number of ordered source rows.
    #[must_use]
    pub const fn population_size(self) -> usize {
        (self.starts.population_size() - 1) + self.block_length
    }

    /// Contiguous rows per selected block.
    #[must_use]
    pub const fn block_length(self) -> usize {
        self.block_length
    }

    /// Number of separately addressed block starts.
    #[must_use]
    pub const fn block_count(self) -> usize {
        self.starts.resample_size()
    }

    /// Exact number of indices in each resample.
    #[must_use]
    pub const fn resample_size(self) -> usize {
        self.output_length
    }

    /// Fill caller-owned indices in block order without allocation or wrapping.
    ///
    /// # Errors
    /// Rejects an incorrect output length before modifying any index.
    ///
    /// # Panics
    /// Panics only if the constructor's validated counter-size invariant
    /// is violated.
    pub fn fill_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), MovingBlockError> {
        if output.len() != self.output_length {
            return Err(MovingBlockError::Design(BootstrapError::OutputLength {
                expected: self.output_length,
                actual: output.len(),
            }));
        }
        for (block, chunk) in output.chunks_exact_mut(self.block_length).enumerate() {
            let draw = u64::try_from(block).expect("invariant: validated block count");
            let start = self.starts.at(seed, replicate, draw);
            for (offset, slot) in chunk.iter_mut().enumerate() {
                *slot = start + offset;
            }
        }
        Ok(())
    }
}

/// Invalid moving-block bootstrap design or fill.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MovingBlockError {
    /// Block length is outside one through population size.
    InvalidBlockLength {
        /// Source row count.
        population_size: usize,
        /// Requested block length.
        block_length: usize,
    },
    /// Underlying bootstrap design or output shape failure.
    Design(BootstrapError),
    /// Total resample length exceeds the host index range.
    OutputSizeOverflow,
}

impl fmt::Display for MovingBlockError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidBlockLength {
                population_size,
                block_length,
            } => write!(
                formatter,
                "block length {block_length} outside 1..={population_size}"
            ),
            Self::Design(error) => fmt::Display::fmt(error, formatter),
            Self::OutputSizeOverflow => formatter.write_str("block resample length overflows"),
        }
    }
}

impl core::error::Error for MovingBlockError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Design(error) => Some(error),
            _ => None,
        }
    }
}
