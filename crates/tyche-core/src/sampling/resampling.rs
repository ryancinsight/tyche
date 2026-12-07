//! Deterministic resampling designs.

use core::{fmt, marker::PhantomData, num::NonZeroUsize};

use super::counter::{BootstrapIndex, Seed, StreamAlgorithm, bounded_index};

/// A validated bootstrap index design over a finite population.
///
/// Each logical address `(seed, replicate, draw)` maps to one population index
/// by exact multiply-high rejection. The design stores only its two validated
/// sizes and a zero-sized algorithm policy; repeated random-access draws and
/// caller-owned fills allocate nothing.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bootstrap<A> {
    population_size: NonZeroUsize,
    resample_size: NonZeroUsize,
    algorithm: PhantomData<A>,
}

impl<A: StreamAlgorithm> Bootstrap<A> {
    /// Construct a bootstrap design.
    ///
    /// `population_size` is the number of source observations and
    /// `resample_size` is the number of indices in each resample. Both must be
    /// non-zero and representable by the counter's `u64` address space.
    ///
    /// # Errors
    ///
    /// Returns [`BootstrapError`] when either size is zero or exceeds the
    /// counter's addressable range.
    pub fn new(population_size: usize, resample_size: usize) -> Result<Self, BootstrapError> {
        let population_size =
            NonZeroUsize::new(population_size).ok_or(BootstrapError::EmptyPopulation)?;
        let resample_size =
            NonZeroUsize::new(resample_size).ok_or(BootstrapError::EmptyResample)?;
        if u64::try_from(population_size.get()).is_err() {
            return Err(BootstrapError::PopulationTooLarge {
                population_size: population_size.get(),
            });
        }
        if u64::try_from(resample_size.get()).is_err() {
            return Err(BootstrapError::ResampleTooLarge {
                resample_size: resample_size.get(),
            });
        }
        Ok(Self {
            population_size,
            resample_size,
            algorithm: PhantomData,
        })
    }

    /// Number of source observations.
    #[must_use]
    pub const fn population_size(self) -> usize {
        self.population_size.get()
    }

    /// Number of indices in each resample.
    #[must_use]
    pub const fn resample_size(self) -> usize {
        self.resample_size.get()
    }

    /// Return the population index at a stable logical address.
    ///
    /// `replicate` identifies the resample and `draw` identifies an output
    /// position within that resample. The mapping is random-access: callers
    /// may evaluate or repeat addresses in any order without mutable RNG state.
    ///
    /// # Panics
    ///
    /// Panics only if an internal conversion invariant established by
    /// [`Self::new`] is violated.
    #[must_use]
    pub fn at(self, seed: Seed, replicate: u64, draw: u64) -> usize {
        bounded_index::<BootstrapIndex, A>(seed, replicate, draw, self.population_size)
    }

    /// Fill one caller-owned resample without allocating.
    ///
    /// The output length must equal [`Self::resample_size`]. The output is not
    /// modified when its length is invalid.
    ///
    /// # Errors
    ///
    /// Returns [`BootstrapError::OutputLength`] when `output` has the wrong
    /// length.
    ///
    /// # Panics
    ///
    /// Panics only if an internal conversion invariant established by
    /// [`Self::new`] is violated.
    pub fn fill_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), BootstrapError> {
        if output.len() != self.resample_size() {
            return Err(BootstrapError::OutputLength {
                expected: self.resample_size(),
                actual: output.len(),
            });
        }
        for (draw, slot) in output.iter_mut().enumerate() {
            *slot = self.at(
                seed,
                replicate,
                u64::try_from(draw).expect("invariant: constructor validates resample size"),
            );
        }
        Ok(())
    }
    /// Evaluate deterministic replicate statistics into caller-owned storage.
    ///
    /// A complete observation is the resampling unit. Represent paired or
    /// multivariate observations as rows, and the same resample indices are
    /// passed to the statistic for every coordinate. No new RNG or allocation
    /// is introduced. Partition output into disjoint replicate ranges to
    /// reproduce the same addresses independent of scheduling. The callback
    /// is responsible for the estimator and for any allocations it performs.
    ///
    /// # Errors
    /// Rejects an empty output, wrong source or scratch length, and replicate
    /// address overflow before modifying either buffer. A failed or nonfinite
    /// statistic leaves the preceding successful output prefix committed;
    /// the failing slot and later slots stay unchanged. Scratch may contain
    /// the failing replicate's indices.
    pub fn evaluate_into<O, T: eunomia::RealField, E>(
        self,
        seed: Seed,
        first_replicate: u64,
        observations: &[O],
        scratch: &mut [usize],
        output: &mut [T],
        mut statistic: impl FnMut(&[O], &[usize]) -> Result<T, E>,
    ) -> Result<(), BootstrapEvaluationError<E>> {
        if observations.len() != self.population_size() {
            return Err(BootstrapEvaluationError::PopulationLength {
                expected: self.population_size(),
                actual: observations.len(),
            });
        }
        if scratch.len() != self.resample_size() {
            return Err(BootstrapEvaluationError::Design(
                BootstrapError::OutputLength {
                    expected: self.resample_size(),
                    actual: scratch.len(),
                },
            ));
        }
        let last = output
            .len()
            .checked_sub(1)
            .ok_or(BootstrapEvaluationError::EmptyOutput)?;
        let last = u64::try_from(last).map_err(|_| BootstrapEvaluationError::ReplicateOverflow)?;
        first_replicate
            .checked_add(last)
            .ok_or(BootstrapEvaluationError::ReplicateOverflow)?;
        for (offset, slot) in output.iter_mut().enumerate() {
            let replicate =
                first_replicate + u64::try_from(offset).expect("validated replicate range");
            self.fill_into(seed, replicate, scratch)
                .map_err(BootstrapEvaluationError::Design)?;
            let value = statistic(observations, scratch)
                .map_err(|error| BootstrapEvaluationError::Statistic { replicate, error })?;
            if !value.is_finite() {
                return Err(BootstrapEvaluationError::NonFinite { replicate });
            }
            *slot = value;
        }
        Ok(())
    }
}

/// A bootstrap design size or output contract failure.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BootstrapError {
    /// The source population contains no observations.
    EmptyPopulation,
    /// A resample contains no output positions.
    EmptyResample,
    /// The population cannot be addressed by Tyche's `u64` counter.
    PopulationTooLarge {
        /// Rejected population size.
        population_size: usize,
    },
    /// The resample cannot be addressed by Tyche's `u64` counter.
    ResampleTooLarge {
        /// Rejected resample size.
        resample_size: usize,
    },
    /// Caller-owned output has the wrong length.
    OutputLength {
        /// Required output length.
        expected: usize,
        /// Supplied output length.
        actual: usize,
    },
}

impl fmt::Display for BootstrapError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyPopulation => formatter.write_str("bootstrap population is empty"),
            Self::EmptyResample => formatter.write_str("bootstrap resample is empty"),
            Self::PopulationTooLarge { population_size } => write!(
                formatter,
                "bootstrap population size {population_size} exceeds the u64 counter range"
            ),
            Self::ResampleTooLarge { resample_size } => write!(
                formatter,
                "bootstrap resample size {resample_size} exceeds the u64 counter range"
            ),
            Self::OutputLength { expected, actual } => write!(
                formatter,
                "bootstrap output length {actual} does not match required length {expected}"
            ),
        }
    }
}

impl core::error::Error for BootstrapError {}

/// Failure of a caller-owned bootstrap evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BootstrapEvaluationError<E> {
    /// The observation slice does not match the design population.
    PopulationLength {
        /// Required population size.
        expected: usize,
        /// Supplied length.
        actual: usize,
    },
    /// Invalid bootstrap scratch shape.
    Design(BootstrapError),
    /// No replicate output slots were supplied.
    EmptyOutput,
    /// The requested replicate range exceeds the counter address space.
    ReplicateOverflow,
    /// A statistic evaluation failed.
    Statistic {
        /// Address of the failing replicate.
        replicate: u64,
        /// Original estimator failure.
        error: E,
    },
    /// The statistic returned a nonfinite result.
    NonFinite {
        /// Address of the failing replicate.
        replicate: u64,
    },
}

impl<E> fmt::Display for BootstrapEvaluationError<E> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PopulationLength { expected, actual } => {
                write!(formatter, "population length {actual}, expected {expected}")
            }
            Self::Design(error) => fmt::Display::fmt(error, formatter),
            Self::EmptyOutput => formatter.write_str("bootstrap evaluation output is empty"),
            Self::ReplicateOverflow => formatter.write_str("bootstrap replicate range overflows"),
            Self::Statistic { replicate, .. } => {
                write!(formatter, "statistic failed at replicate {replicate}")
            }
            Self::NonFinite { replicate } => {
                write!(formatter, "nonfinite statistic at replicate {replicate}")
            }
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for BootstrapEvaluationError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Design(error) => Some(error),
            Self::Statistic { error, .. } => Some(error),
            _ => None,
        }
    }
}
