//! Uniform random permutations and samples without replacement.
//!
//! Every draw is an exact multiply-high rejection reduction of a counter word
//! at a stable `(seed, replicate, draw)` address, as in [`Bootstrap`](super::Bootstrap),
//! so results replay bit for bit across platforms and worker counts and no
//! mutable generator state is shared. Each algorithm owns its own stream
//! domain; the algorithm is part of the replay contract.

use core::{fmt, marker::PhantomData, num::NonZeroUsize};

use super::counter::{
    FloydSelection, PermutationSwap, Seed, SelectionScan, StreamAlgorithm, bounded_index,
};

/// Uniform random permutations by Fisher–Yates on a counter stream.
///
/// Position `i` (from the end) swaps with a uniform index in `0..=i` drawn at
/// address `(seed, replicate, i)`, so every one of the `n!` orders is equally
/// likely and each replicate is an independent permutation. The design is a
/// zero-sized policy; shuffling allocates nothing.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Permutation<A> {
    algorithm: PhantomData<A>,
}

impl<A: StreamAlgorithm> Permutation<A> {
    /// Construct the permutation policy.
    pub const fn new() -> Self {
        Self {
            algorithm: PhantomData,
        }
    }

    /// Shuffle a caller-owned slice in place.
    ///
    /// # Errors
    ///
    /// Returns [`PermutationError::TooLarge`] when the slice length exceeds the
    /// counter's `u64` address space; the slice is then unchanged.
    ///
    /// # Panics
    ///
    /// Panics only if an internal index-conversion invariant is violated.
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::{Permutation, Seed, SplitMix64};
    ///
    /// let mut values = [10, 20, 30, 40, 50];
    /// Permutation::<SplitMix64>::new()
    ///     .shuffle_in_place(Seed::new(7), 0, &mut values)
    ///     .unwrap();
    /// let mut sorted = values;
    /// sorted.sort_unstable();
    /// assert_eq!(sorted, [10, 20, 30, 40, 50]);
    /// ```
    pub fn shuffle_in_place<T>(
        self,
        seed: Seed,
        replicate: u64,
        values: &mut [T],
    ) -> Result<(), PermutationError> {
        address_count(values.len())?;
        for position in (1..values.len()).rev() {
            let bound = NonZeroUsize::new(position + 1).expect("invariant: position + 1 > 0");
            let draw = u64::try_from(position).expect("invariant: length fits u64");
            let other = bounded_index::<PermutationSwap, A>(seed, replicate, draw, bound);
            values.swap(position, other);
        }
        Ok(())
    }

    /// Write a uniform permutation of `0..output.len()` into `output`.
    ///
    /// Equivalent to filling `output` with `0, 1, …` and calling
    /// [`Self::shuffle_in_place`].
    ///
    /// # Errors
    ///
    /// Returns [`PermutationError::TooLarge`] when the output length exceeds
    /// the counter's `u64` address space; the output is then unchanged.
    pub fn fill_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), PermutationError> {
        address_count(output.len())?;
        for (index, slot) in output.iter_mut().enumerate() {
            *slot = index;
        }
        self.shuffle_in_place(seed, replicate, output)
    }
}

/// Uniform `k`-subsets of `0..n` (sampling without replacement).
///
/// Two exact algorithms, each uniform over all `C(n, k)` subsets and each
/// returning the subset in increasing order:
///
/// - [`Self::scan_into`] (selection sampling, Knuth's Algorithm S) visits
///   every population index once: `O(n)` draws, `O(1)` extra storage. Best
///   when `k` is a sizable fraction of `n`.
/// - [`Self::floyd_into`] (Floyd's algorithm) makes exactly `k` draws and
///   keeps the sorted output as its set: `O(k²)` moves in the worst case and
///   no extra storage. Best when `k` is much smaller than `n`.
///
/// The two algorithms use different stream domains, so they return different
/// (equally uniform) subsets for the same address.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Subsample<A> {
    population_size: NonZeroUsize,
    sample_size: usize,
    algorithm: PhantomData<A>,
}

impl<A: StreamAlgorithm> Subsample<A> {
    /// Construct a design drawing `sample_size` of `population_size` indices.
    ///
    /// # Errors
    ///
    /// Returns [`PermutationError`] when the population is empty or exceeds
    /// the counter's address space, or the sample is larger than the
    /// population.
    pub fn new(population_size: usize, sample_size: usize) -> Result<Self, PermutationError> {
        let population = NonZeroUsize::new(population_size).ok_or(PermutationError::Empty)?;
        address_count(population_size)?;
        if sample_size > population_size {
            return Err(PermutationError::SampleTooLarge {
                population_size,
                sample_size,
            });
        }
        Ok(Self {
            population_size: population,
            sample_size,
            algorithm: PhantomData,
        })
    }

    /// Number of population indices.
    #[must_use]
    pub const fn population_size(self) -> usize {
        self.population_size.get()
    }

    /// Number of indices in each sample.
    #[must_use]
    pub const fn sample_size(self) -> usize {
        self.sample_size
    }

    /// Fill `output` with an increasing uniform subset by selection sampling.
    ///
    /// Population index `t` is kept when a uniform draw in
    /// `0..(n - t)` at address `(seed, replicate, t)` is below the number
    /// still needed, which keeps every `k`-subset equally likely.
    ///
    /// # Errors
    ///
    /// Returns [`PermutationError::OutputLength`] when `output.len()` differs
    /// from [`Self::sample_size`]; the output is then unchanged.
    ///
    /// # Panics
    ///
    /// Panics only if an internal index-conversion invariant is violated.
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::{Seed, SplitMix64, Subsample};
    ///
    /// let design = Subsample::<SplitMix64>::new(100, 5).unwrap();
    /// let mut chosen = [0_usize; 5];
    /// design.scan_into(Seed::new(3), 0, &mut chosen).unwrap();
    /// assert!(chosen.windows(2).all(|pair| pair[0] < pair[1]));
    /// assert!(chosen.iter().all(|&index| index < 100));
    /// ```
    pub fn scan_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), PermutationError> {
        self.check_output(output)?;
        let population = self.population_size.get();
        let mut filled = 0;
        for index in 0..population {
            let needed = output.len() - filled;
            if needed == 0 {
                break;
            }
            if needed == population - index {
                // Every remaining index is kept (its draw would always be
                // below `needed`), so copy them without drawing.
                for (slot, kept) in output[filled..].iter_mut().zip(index..) {
                    *slot = kept;
                }
                break;
            }
            let remaining = NonZeroUsize::new(population - index)
                .expect("invariant: index is below the population");
            let draw = u64::try_from(index).expect("invariant: population fits u64");
            if bounded_index::<SelectionScan, A>(seed, replicate, draw, remaining) < needed {
                output[filled] = index;
                filled += 1;
            }
        }
        Ok(())
    }

    /// Fill `output` with an increasing uniform subset by Floyd's algorithm.
    ///
    /// For `j` from `n - k` to `n - 1`, a uniform draw `t` in `0..=j` at
    /// address `(seed, replicate, j)` joins the subset, or `j` joins when `t`
    /// is already present. The output doubles as the sorted set.
    ///
    /// # Errors
    ///
    /// Returns [`PermutationError::OutputLength`] when `output.len()` differs
    /// from [`Self::sample_size`]; the output is then unchanged.
    ///
    /// # Panics
    ///
    /// Panics only if an internal index-conversion invariant is violated.
    pub fn floyd_into(
        self,
        seed: Seed,
        replicate: u64,
        output: &mut [usize],
    ) -> Result<(), PermutationError> {
        self.check_output(output)?;
        let population = self.population_size.get();
        for (filled, upper) in ((population - output.len())..population).enumerate() {
            let bound = NonZeroUsize::new(upper + 1).expect("invariant: upper + 1 > 0");
            let draw = u64::try_from(upper).expect("invariant: population fits u64");
            let candidate = bounded_index::<FloydSelection, A>(seed, replicate, draw, bound);
            // A present candidate is replaced by `upper`, which exceeds every
            // earlier member and is appended; a fresh candidate is inserted at
            // its sorted position.
            match output[..filled].binary_search(&candidate) {
                Ok(_) => output[filled] = upper,
                Err(position) => {
                    output.copy_within(position..filled, position + 1);
                    output[position] = candidate;
                }
            }
        }
        Ok(())
    }

    fn check_output(self, output: &[usize]) -> Result<(), PermutationError> {
        if output.len() == self.sample_size {
            Ok(())
        } else {
            Err(PermutationError::OutputLength {
                expected: self.sample_size,
                actual: output.len(),
            })
        }
    }
}

fn address_count(len: usize) -> Result<(), PermutationError> {
    u64::try_from(len)
        .map(|_| ())
        .map_err(|_| PermutationError::TooLarge { len })
}

/// A permutation or subsample size or output contract failure.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PermutationError {
    /// The population contains no indices.
    Empty,
    /// The length cannot be addressed by Tyche's `u64` counter.
    TooLarge {
        /// Rejected length.
        len: usize,
    },
    /// The sample is larger than the population.
    SampleTooLarge {
        /// Population size.
        population_size: usize,
        /// Rejected sample size.
        sample_size: usize,
    },
    /// The output slice does not have the design's sample size.
    OutputLength {
        /// Required length.
        expected: usize,
        /// Supplied length.
        actual: usize,
    },
}

impl fmt::Display for PermutationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => formatter.write_str("population must contain at least one index"),
            Self::TooLarge { len } => {
                write!(
                    formatter,
                    "length {len} exceeds the u64 counter address space"
                )
            }
            Self::SampleTooLarge {
                population_size,
                sample_size,
            } => write!(
                formatter,
                "sample of {sample_size} exceeds population of {population_size}"
            ),
            Self::OutputLength { expected, actual } => write!(
                formatter,
                "output length {actual} does not match sample size {expected}"
            ),
        }
    }
}

impl core::error::Error for PermutationError {}
