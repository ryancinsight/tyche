//! Exact bounded-integer reduction shared by discrete samplers.

use core::num::{NonZeroU64, NonZeroUsize};

use super::{Counter, Seed, StreamAlgorithm, StreamDomain};

/// Reduce a typed counter word into a non-zero `u64` bound by multiply-high rejection.
///
/// Rejected words advance only the retry coordinate for this logical address;
/// the caller's index and draw coordinates remain stable and random-accessible.
/// The odd retry step is a permutation for each address, so an accepted
/// word exists. Equal accepted-word counts do not prove independent draws.
pub(in crate::sampling) fn bounded_integer<D: StreamDomain, A: StreamAlgorithm>(
    seed: Seed,
    index: u64,
    draw: u64,
    bound: NonZeroU64,
) -> u64 {
    let bound = bound.get();
    let rejection_threshold = bound.wrapping_neg() % bound;
    let mut attempt = 0_u64;

    loop {
        let word = Counter::<D, A>::retry_word(seed, index, draw, attempt);
        let product = u128::from(word) * u128::from(bound);
        let low = u64::try_from(product & u128::from(u64::MAX))
            .expect("invariant: product low half is bounded by u64");
        if low >= rejection_threshold {
            return u64::try_from(product >> 64)
                .expect("invariant: product high half is bounded by u64");
        }
        attempt = attempt.wrapping_add(1);
    }
}

/// Reduce a typed counter word into a non-zero host `usize` index.
///
/// This owns the two conversions every bounded sampler restates: the validated
/// `usize` bound into the counter's `u64` domain, and the reduced word back
/// into the host index domain. The bound is non-zero by construction, so the
/// intermediate stays a `NonZeroU64` and the reduction never divides by zero.
pub(in crate::sampling) fn bounded_index<D: StreamDomain, A: StreamAlgorithm>(
    seed: Seed,
    index: u64,
    draw: u64,
    bound: NonZeroUsize,
) -> usize {
    let bound = NonZeroU64::new(
        u64::try_from(bound.get())
            .expect("invariant: Tyche supports targets with at most 64-bit usize"),
    )
    .expect("invariant: a validated non-zero usize bound stays non-zero as u64");
    usize::try_from(bounded_integer::<D, A>(seed, index, draw, bound))
        .expect("invariant: the reduced index is below the usize bound")
}
