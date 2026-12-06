//! Bootstrap resampling contracts.
//!
//! The allocation window counts allocations made by the calling thread
//! only, through the stack's shared `mnemosyne::counting` instrument.

use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{Bootstrap, BootstrapError, Seed, SplitMix64};

const SEED: Seed = Seed::new(0x5459_4348_455F_4253);

#[test]
fn bootstrap_sizes_are_validated() {
    assert_eq!(
        Bootstrap::<SplitMix64>::new(0, 4),
        Err(BootstrapError::EmptyPopulation)
    );
    assert_eq!(
        Bootstrap::<SplitMix64>::new(4, 0),
        Err(BootstrapError::EmptyResample)
    );

    let design = Bootstrap::<SplitMix64>::new(7, 5).expect("positive sizes");
    assert_eq!(design.population_size(), 7);
    assert_eq!(design.resample_size(), 5);
}

#[test]
fn bootstrap_is_random_access_and_stays_in_population_support() {
    let design = Bootstrap::<SplitMix64>::new(7, 5).expect("positive sizes");
    let forward: Vec<_> = (0_u64..12).map(|draw| design.at(SEED, 3, draw)).collect();

    assert!(forward.iter().all(|&index| index < 7));
    for draw in (0_u64..12).rev() {
        assert_eq!(
            design.at(SEED, 3, draw),
            forward[usize::try_from(draw).expect("bounded test address")]
        );
    }
    assert_eq!(SplitMix64::VERSION.get(), 2, "known-answer stream version");
    let known_answer = Bootstrap::<SplitMix64>::new(5, 5).expect("known-answer sizes");
    assert_eq!(
        known_answer.at(Seed::new(42), 0, 0),
        1,
        "version-2 SplitMix64 bootstrap known-answer vector"
    );
    assert_eq!(
        (0_u64..5)
            .map(|draw| known_answer.at(Seed::new(42), 0, draw))
            .collect::<Vec<_>>(),
        vec![1, 0, 4, 3, 0],
        "version-2 SplitMix64 bootstrap replay vector"
    );
    assert_eq!(
        design.at(SEED, 2, 0),
        design.at(SEED, 2, 0),
        "repeated addresses remain stable"
    );
    let other_replicate: Vec<_> = (0_u64..12).map(|draw| design.at(SEED, 4, draw)).collect();
    assert_ne!(forward, other_replicate, "replicate separates the stream");
}

#[test]
fn bootstrap_fill_is_caller_owned_and_failure_atomic() {
    let design = Bootstrap::<SplitMix64>::new(11, 4).expect("positive sizes");
    let mut output = [usize::MAX; 4];
    design
        .fill_into(SEED, 9, &mut output)
        .expect("exact output length");
    assert!(output.iter().all(|&index| index < 11));

    let mut wrong_length = [usize::MAX; 3];
    assert_eq!(
        design.fill_into(SEED, 9, &mut wrong_length),
        Err(BootstrapError::OutputLength {
            expected: 4,
            actual: 3
        })
    );
    assert_eq!(wrong_length, [usize::MAX; 3]);
}

#[test]
fn bootstrap_fill_allocates_nothing_after_construction() {
    let design = Bootstrap::<SplitMix64>::new(31, 64).expect("positive sizes");
    let mut output = [0_usize; 64];
    let ((), allocations) = measure(|| {
        design
            .fill_into(SEED, 12, &mut output)
            .expect("exact output length");
    });

    assert_eq!(allocations, AllocationDelta::default());
    assert!(output.iter().all(|&index| index < 31));
}

#[cfg(target_pointer_width = "64")]
#[test]
fn bootstrap_indices_are_distinct_for_a_rejecting_population() {
    // At N=2^63+1, the old retry schedule aliases later draw addresses.
    // Under independent uniform draws the probability of any collision is
    // at most C(4096,2)/N < 9.1e-13. This is a fixed regression witness,
    // not a proof of independent sampling.
    let seed = Seed::new(0x5459_4348_455F_4247);
    let design = Bootstrap::<SplitMix64>::new((1_usize << 63) + 1, 4096).expect("positive sizes");
    let mut draws: Vec<_> = (0..4096).map(|draw| design.at(seed, 0, draw)).collect();
    draws.sort_unstable();
    draws.dedup();
    assert_eq!(
        draws.len(),
        4096,
        "retry addresses must not alias later draws"
    );
}

#[cfg(target_pointer_width = "64")]
#[test]
fn bootstrap_rejected_first_word_matches_v2_known_answer() {
    let seed = Seed::new(0x5459_4348_455F_4247);
    let design = Bootstrap::<SplitMix64>::new((1_usize << 63) + 1, 4096).expect("positive sizes");
    // Independent integer oracle: first word 0xa015cb51893a8081 is
    // rejected; attempt 3 of the proposed v2 schedule is accepted.
    assert_eq!(design.at(seed, 0, 1), 2_750_462_919_795_057_047);
}

#[cfg(target_pointer_width = "64")]
#[test]
fn rejecting_bootstrap_draws_allocate_nothing() {
    let design = Bootstrap::<SplitMix64>::new((1_usize << 63) + 1, 64).expect("positive sizes");
    let mut output = [0_usize; 64];
    let seed = Seed::new(0x5459_4348_455F_4247);
    let ((), allocations) = measure(|| {
        design
            .fill_into(seed, 0, &mut output)
            .expect("exact length");
    });
    assert_eq!(output[1], 2_750_462_919_795_057_047);
    assert_eq!(allocations, AllocationDelta::default());
}
