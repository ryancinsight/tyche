//! Compile-time Sobol scrambling policies.

use core::marker::PhantomData;

use crate::sampling::counter::{Counter, Seed, SobolDigitalShift, SobolOwen, StreamAlgorithm};

mod private {
    pub trait Sealed {
        // Only the digital shift commutes with Gray-code updates.
        fn shift(&self, _dimension: usize) -> u32 {
            0
        }

        fn finish(&self, _dimension: usize, word: u32) -> u32 {
            word
        }
    }
}

/// A statically dispatched Sobol scrambling policy.
///
/// The policies are [`Unscrambled`], [`DigitalShift`] and [`Owen`]. The
/// policy is selected once at the design boundary and monomorphizes the whole
/// coordinate kernel without a per-coordinate vtable branch.
pub trait SobolScramble: private::Sealed + Copy {}

/// Preserve the canonical, unshifted Sobol points.
#[must_use]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct Unscrambled;

impl private::Sealed for Unscrambled {}

impl SobolScramble for Unscrambled {}

/// Apply one deterministic base-two digital shift per dimension.
///
/// XOR by a fixed 32-bit word is a bijection of dyadic cells at every
/// representable resolution. It permutes cell counts and preserves
/// stratification. See [`Owen`] for prefix-dependent permutations.
///
/// # Examples
///
/// ```
/// use tyche_core::{DigitalShift, Seed, SplitMix64};
///
/// let shift = DigitalShift::<SplitMix64>::new(Seed::new(17));
/// assert_eq!(shift.seed(), Seed::new(17));
/// ```
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DigitalShift<A> {
    seed: Seed,
    algorithm: PhantomData<A>,
}

impl<A: StreamAlgorithm> DigitalShift<A> {
    /// Construct a versioned digital shift from a study seed.
    pub const fn new(seed: Seed) -> Self {
        Self {
            seed,
            algorithm: PhantomData,
        }
    }

    /// Stable shift seed.
    pub const fn seed(self) -> Seed {
        self.seed
    }
}

impl<A: StreamAlgorithm> private::Sealed for DigitalShift<A> {
    #[inline]
    fn shift(&self, dimension: usize) -> u32 {
        let Ok(dimension) = u64::try_from(dimension) else {
            unreachable!("invariant: supported Sobol dimensions fit in u64");
        };
        let high = Counter::<SobolDigitalShift, A>::word(self.seed, dimension, 0) >> 32;
        match u32::try_from(high) {
            Ok(value) => value,
            Err(_) => unreachable!("invariant: the high half of a u64 fits in u32"),
        }
    }
}

impl<A: StreamAlgorithm> SobolScramble for DigitalShift<A> {}

#[inline]
pub(super) fn shift<S: SobolScramble>(policy: &S, dimension: usize) -> u32 {
    private::Sealed::shift(policy, dimension)
}

/// Seeded binary nested Owen permutations on all 32 coordinate bits.
///
/// Each input prefix selects a pseudorandom identity or swap for its next
/// digit. Equal prefixes share the same choice even across disjoint ranges.
/// Each level therefore bijects dyadic intervals, preserving net parameters.
/// Use distinct independently chosen seeds for replicate estimates.
///
/// ```
/// use tyche_core::{Owen, Seed, SplitMix64};
///
/// let policy = Owen::<SplitMix64>::new(Seed::new(71));
/// assert_eq!(policy.seed(), Seed::new(71));
/// ```
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Owen<A> {
    seed: Seed,
    algorithm: PhantomData<A>,
}

impl<A: StreamAlgorithm> Owen<A> {
    /// Choose a reproducible scramble for the complete sequence.
    pub const fn new(seed: Seed) -> Self {
        Self {
            seed,
            algorithm: PhantomData,
        }
    }

    /// Study seed identifying this replicate.
    pub const fn seed(self) -> Seed {
        self.seed
    }
}

impl<A: StreamAlgorithm> private::Sealed for Owen<A> {
    fn finish(&self, dimension: usize, word: u32) -> u32 {
        // A leading one distinguishes the root from every all-zero prefix.
        // Before each draw the node occupies at most 32 bits, so the packed
        // (dimension, node) address is injective within a replicate.
        let axis = u64::try_from(dimension).expect("bounded Sobol dimension") << 32;
        let mut node = 1_u64;
        let mut result = 0;
        for bit in (0..32).rev() {
            let choice = Counter::<SobolOwen, A>::word(self.seed, axis | node, 0);
            let digit = (word >> bit) & 1;
            result = (result << 1) | (digit ^ u32::from(choice >> 63 != 0));
            node = (node << 1) | u64::from(digit);
        }
        result
    }
}

impl<A: StreamAlgorithm> SobolScramble for Owen<A> {}

pub(super) fn finish<S: SobolScramble>(policy: &S, dimension: usize, word: u32) -> u32 {
    private::Sealed::finish(policy, dimension, word)
}
