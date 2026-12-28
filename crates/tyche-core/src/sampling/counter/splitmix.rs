//! Domain-separated `SplitMix64` counter schedule.

use core::{marker::PhantomData, num::NonZeroU32};

use super::{SampleScalar, Seed, StreamDomain};

const INDEX_STEP: u64 = 0x9E37_79B9_7F4A_7C15;
const DRAW_STEP: u64 = 0xD1B5_4A32_D192_ED03;
const RETRY_STEP: u64 = 0xA24B_AED4_963E_E407;

mod private {
    use super::{Seed, StreamDomain};

    pub trait Sealed {}

    pub trait Generate {
        fn word<D: StreamDomain>(seed: Seed, index: u64, draw: u64, attempt: u64) -> u64;
    }
}

/// Stable serialized identity of a counter-stream schedule.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(transparent)]
pub struct StreamVersion(NonZeroU32);

impl StreamVersion {
    /// Construct a stream-version value.
    #[must_use]
    pub const fn new(value: u32) -> Option<Self> {
        match NonZeroU32::new(value) {
            Some(value) => Some(Self(value)),
            None => None,
        }
    }

    /// Stable integer representation.
    #[must_use]
    pub const fn get(self) -> u32 {
        self.0.get()
    }
}

/// Zero-sized `SplitMix64` mixing policy.
///
/// The finalizer is Stafford's Mix13 permutation as described in Section 2.4
/// of Steele, Lea, and Flood, *Fast Splittable Pseudorandom Number
/// Generators* (OOPSLA 2014). Tyche applies that permutation at each typed
/// domain-tagged `(index, draw)` key; it does not maintain mutable RNG state.
#[must_use]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SplitMix64;

impl SplitMix64 {
    /// Version of Tyche's domain-separated counter schedule.
    pub const VERSION: StreamVersion =
        StreamVersion(NonZeroU32::new(2).expect("nonzero stream version"));

    const fn mix(mut value: u64) -> u64 {
        value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        value ^ (value >> 31)
    }
}

/// A compile-time counter-stream algorithm and replay version.
///
/// The trait is sealed: new algorithms land in Tyche with known-answer vectors
/// and a distinct semantic type. Callers select the algorithm explicitly in
/// [`Counter`] and every distribution or design that consumes it. For each
/// fixed seed, domain, and index, an implementation must map the complete
/// `u64` draw coordinate bijectively over `u64`. For each fixed draw, the
/// retry coordinate must also be a bijection; bounded rejection relies on
/// an accepted word existing in that finite permutation.
pub trait StreamAlgorithm: private::Sealed + private::Generate + Copy {
    /// Stable replay version.
    const VERSION: StreamVersion;
}

impl private::Sealed for SplitMix64 {}

impl private::Generate for SplitMix64 {
    fn word<D: StreamDomain>(seed: Seed, index: u64, draw: u64, attempt: u64) -> u64 {
        let key = seed
            .bits()
            .wrapping_add(D::TAG)
            .wrapping_add(index.wrapping_mul(INDEX_STEP))
            .wrapping_add(draw.wrapping_mul(DRAW_STEP))
            .wrapping_add(attempt.wrapping_mul(RETRY_STEP));
        Self::mix(key)
    }
}

impl StreamAlgorithm for SplitMix64 {
    const VERSION: StreamVersion = Self::VERSION;
}

/// Zero-sized counter stream in compile-time domain `D`.
///
/// Domain selection is monomorphized. For a fixed seed and any two distinct
/// domain tags, equal `(index, draw)` coordinates produce distinct words
/// because modular addition and Mix13 are bijections on `u64`. The index and
/// draw steps are odd, so either coordinate is also bijective while the other
/// coordinates remain fixed.
#[must_use]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Counter<D, A> {
    _policy: PhantomData<(D, A)>,
}

impl<D: StreamDomain, A: StreamAlgorithm> Counter<D, A> {
    /// Version of the counter schedule.
    pub const VERSION: StreamVersion = A::VERSION;

    /// Mix a typed logical coordinate into a pseudorandom word.
    #[must_use]
    pub fn word(seed: Seed, index: u64, draw: u64) -> u64 {
        Self::retry_word(seed, index, draw, 0)
    }

    pub(in crate::sampling) fn retry_word(seed: Seed, index: u64, draw: u64, attempt: u64) -> u64 {
        <A as private::Generate>::word::<D>(seed, index, draw, attempt)
    }

    /// Map a logical coordinate into `T`'s native grid in `[0, 1)`.
    #[must_use]
    pub fn unit<T: SampleScalar>(seed: Seed, index: u64, draw: u64) -> T {
        T::unit_from_word(Self::word(seed, index, draw))
    }

    /// Map a logical coordinate into the open unit interval `(0, 1)`.
    ///
    /// The native scalar mapping moves the otherwise-zero cell to a positive
    /// half-cell midpoint, preventing either logarithm endpoint from appearing
    /// in inverse-transform samplers.
    #[must_use]
    pub fn open_unit<T: SampleScalar>(seed: Seed, index: u64, draw: u64) -> T {
        T::open_unit_from_word(Self::word(seed, index, draw))
    }
}

#[cfg(test)]
mod tests {
    use alloc::vec::Vec;

    use super::super::domain::{
        BetaDraw, BootstrapIndex, CategoricalSelection, ChiDraw, ExpZig, FloydSelection, GammaDraw,
        INTERNAL_TAGS, NormalZig, PermutationSwap, SelectionScan, StudentDraw,
    };
    use super::*;

    // Solve for the draw offset modulo 2^64 rather than enumerating it.
    // Invert the actual production step, not a duplicated literal.
    fn inverse_odd(value: u64) -> u64 {
        let mut inverse = 1_u64;
        for _ in 0..6 {
            inverse = inverse.wrapping_mul(2_u64.wrapping_sub(value.wrapping_mul(inverse)));
        }
        assert_eq!(value.wrapping_mul(inverse), 1);
        inverse
    }

    fn translated_offsets(seed_radius: i64, index_radius: i64, inverse: u64) -> Vec<u64> {
        let mut values = Vec::new();
        for seed in -seed_radius..=seed_radius {
            for index in -index_radius..=index_radius {
                values.push(
                    seed.cast_unsigned()
                        .wrapping_add(index.cast_unsigned().wrapping_mul(INDEX_STEP))
                        .wrapping_mul(inverse),
                );
            }
        }
        values.sort_unstable();
        values
    }

    fn linear_count(values: &[u64], low: u64, high: u64) -> usize {
        values.partition_point(|&value| value <= high)
            - values.partition_point(|&value| value < low)
    }

    fn circular_count(values: &[u64], center: u64, radius: u64) -> usize {
        let low = center.wrapping_sub(radius);
        let high = center.wrapping_add(radius);
        if low <= high {
            linear_count(values, low, high)
        } else {
            linear_count(values, 0, high) + linear_count(values, low, u64::MAX)
        }
    }

    fn check_box(values: &[u64], offsets: &[u64], radius: u64, inverse: u64) {
        for &offset in offsets {
            for attempt in -64_i64..=64 {
                let center = offset
                    .wrapping_add(attempt.cast_unsigned().wrapping_mul(RETRY_STEP))
                    .wrapping_neg()
                    .wrapping_mul(inverse);
                let expected = usize::from(offset == 0 && attempt == 0);
                assert_eq!(
                    circular_count(values, center, radius),
                    expected,
                    "retry lattice collision: offset={offset:#018x}, attempt={attempt}"
                );
            }
        }
    }

    #[test]
    fn retry_key_lattice_excludes_local_aliases() {
        let inverse = inverse_odd(DRAW_STEP);
        let first = translated_offsets(0, 1 << 16, inverse);
        check_box(&first, &[0], 1 << 30, inverse);
        let second = translated_offsets(16, 1 << 12, inverse);
        // Every domain that reduces through retry words, each unordered pair
        // of them once, and each against every other internal domain.
        let sources = [
            BootstrapIndex::TAG,
            CategoricalSelection::TAG,
            PermutationSwap::TAG,
            SelectionScan::TAG,
            FloydSelection::TAG,
            NormalZig::TAG,
            ExpZig::TAG,
            GammaDraw::TAG,
            BetaDraw::TAG,
            StudentDraw::TAG,
            ChiDraw::TAG,
        ];
        let mut offsets = Vec::from([0_u64]);
        for (position, &source) in sources.iter().enumerate() {
            for other in INTERNAL_TAGS {
                if source != other && !sources[..position].contains(&other) {
                    offsets.push(source.wrapping_sub(other));
                }
            }
        }
        assert_eq!(
            offsets.len(),
            1 + sources.len() * (2 * INTERNAL_TAGS.len() - sources.len() - 1) / 2
        );
        check_box(&second, &offsets, 1 << 25, inverse);

        for attempt in 1_u64..=64 {
            let offset = attempt.wrapping_mul(RETRY_STEP);
            assert!(offset.min(offset.wrapping_neg()) >= 1_u64 << 32);
        }
        let seed = Seed::new(42);
        assert_ne!(
            Counter::<BootstrapIndex, SplitMix64>::retry_word(seed, 0, 0, 0),
            Counter::<BootstrapIndex, SplitMix64>::retry_word(seed, 0, 0, 1 << 63)
        );
    }
}
