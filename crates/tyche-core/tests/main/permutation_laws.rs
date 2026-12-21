//! Permutation and sampling-without-replacement contracts: frozen replay
//! vectors, exact uniformity on small populations, validity and allocation.

use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{Permutation, PermutationError, Seed, SplitMix64, Subsample};

type Shuffle = Permutation<SplitMix64>;
type Choose = Subsample<SplitMix64>;

/// Frozen at stream version 2 (tyche-core 0.7.7). Changing any of these is a
/// replay-contract change and needs a new stream version and migration note.
#[test]
fn replay_vectors_are_frozen() {
    let mut order = [0_usize; 8];
    for (replicate, expected) in [(0, [2, 1, 3, 7, 4, 5, 0, 6]), (1, [2, 7, 4, 0, 1, 5, 3, 6])] {
        Shuffle::new()
            .fill_into(Seed::new(7), replicate, &mut order)
            .expect("addressable");
        assert_eq!(order, expected);
    }
    let design = Choose::new(20, 5).expect("valid");
    let mut chosen = [0_usize; 5];
    for (replicate, scan, floyd) in [
        (0, [2, 3, 6, 12, 15], [2, 3, 7, 9, 15]),
        (1, [1, 11, 12, 15, 19], [6, 13, 14, 16, 19]),
    ] {
        design
            .scan_into(Seed::new(7), replicate, &mut chosen)
            .expect("valid");
        assert_eq!(chosen, scan);
        design
            .floyd_into(Seed::new(7), replicate, &mut chosen)
            .expect("valid");
        assert_eq!(chosen, floyd);
    }
}

/// Pearson chi-square of observed counts against a uniform expectation.
#[expect(clippy::cast_precision_loss, reason = "small counts")]
fn chi_square(counts: &[u32], total: u32) -> f64 {
    let expected = f64::from(total) / counts.len() as f64;
    counts
        .iter()
        .map(|&count| (f64::from(count) - expected).powi(2) / expected)
        .sum()
}

#[test]
fn shuffles_are_uniform_over_all_orders() {
    // 4! = 24 orders, 48,000 replicates: chi-square with 23 degrees of
    // freedom exceeds 49.7 with probability below 1e-3.
    let mut counts = [0_u32; 24];
    let mut order = [0_u8; 4];
    for replicate in 0..48_000 {
        order = [0, 1, 2, 3];
        Shuffle::new()
            .shuffle_in_place(Seed::new(11), replicate, &mut order)
            .expect("addressable");
        // Lehmer code of the order.
        let mut code = 0;
        for (position, &value) in order.iter().enumerate() {
            let smaller_after = order[position + 1..]
                .iter()
                .filter(|&&later| later < value)
                .count();
            code = code * (4 - position) + smaller_after;
        }
        counts[code] += 1;
    }
    assert_eq!(order.iter().map(|&v| u32::from(v)).sum::<u32>(), 6);
    assert!(counts.iter().all(|&count| count > 0));
    let statistic = chi_square(&counts, 48_000);
    assert!(statistic < 49.7, "chi-square {statistic}");
}

#[test]
fn both_subsample_algorithms_are_uniform_over_all_subsets() {
    // C(6, 3) = 20 subsets, 40,000 replicates each: chi-square with 19
    // degrees of freedom exceeds 43.8 with probability below 1e-3.
    let design = Choose::new(6, 3).expect("valid");
    for floyd in [false, true] {
        let mut counts = [0_u32; 64];
        let mut chosen = [0_usize; 3];
        for replicate in 0..40_000 {
            if floyd {
                design.floyd_into(Seed::new(5), replicate, &mut chosen)
            } else {
                design.scan_into(Seed::new(5), replicate, &mut chosen)
            }
            .expect("valid");
            assert!(chosen.windows(2).all(|pair| pair[0] < pair[1]));
            assert!(chosen.iter().all(|&index| index < 6));
            counts[chosen.iter().map(|&index| 1 << index).sum::<usize>()] += 1;
        }
        let subsets: Vec<u32> = (0..64_usize)
            .filter(|mask| mask.count_ones() == 3)
            .map(|mask| counts[mask])
            .collect();
        assert_eq!(subsets.len(), 20);
        assert_eq!(subsets.iter().sum::<u32>(), 40_000);
        let statistic = chi_square(&subsets, 40_000);
        assert!(statistic < 43.8, "floyd {floyd}: chi-square {statistic}");
    }
}

#[test]
fn edge_sizes_and_errors() {
    let mut empty: [u8; 0] = [];
    assert_eq!(
        Shuffle::new().shuffle_in_place(Seed::new(1), 0, &mut empty),
        Ok(())
    );
    let mut single = [9];
    Shuffle::new()
        .shuffle_in_place(Seed::new(1), 0, &mut single)
        .expect("addressable");
    assert_eq!(single, [9]);
    // k = n selects everything, k = 0 selects nothing.
    let all = Choose::new(5, 5).expect("valid");
    let mut chosen = [0_usize; 5];
    all.scan_into(Seed::new(2), 0, &mut chosen).expect("valid");
    assert_eq!(chosen, [0, 1, 2, 3, 4]);
    all.floyd_into(Seed::new(2), 0, &mut chosen).expect("valid");
    assert_eq!(chosen, [0, 1, 2, 3, 4]);
    let none = Choose::new(5, 0).expect("valid");
    assert_eq!(none.scan_into(Seed::new(2), 0, &mut []), Ok(()));
    assert_eq!(none.floyd_into(Seed::new(2), 0, &mut []), Ok(()));
    assert_eq!(Choose::new(0, 0), Err(PermutationError::Empty));
    assert_eq!(
        Choose::new(3, 4),
        Err(PermutationError::SampleTooLarge {
            population_size: 3,
            sample_size: 4,
        })
    );
    let mut wrong = [7_usize; 2];
    assert_eq!(
        all.scan_into(Seed::new(2), 0, &mut wrong),
        Err(PermutationError::OutputLength {
            expected: 5,
            actual: 2,
        })
    );
    assert_eq!(wrong, [7, 7]);
}

#[test]
fn shuffling_and_subsampling_allocate_nothing() {
    let mut order = [0_usize; 256];
    let mut chosen = [0_usize; 16];
    let design = Choose::new(1_000, 16).expect("valid");
    let ((), allocations) = measure(|| {
        Shuffle::new()
            .fill_into(Seed::new(3), 0, &mut order)
            .expect("addressable");
        design
            .scan_into(Seed::new(3), 0, &mut chosen)
            .expect("valid");
        design
            .floyd_into(Seed::new(3), 1, &mut chosen)
            .expect("valid");
    });
    assert_eq!(allocations, AllocationDelta::default());
    let mut sorted = order;
    sorted.sort_unstable();
    assert!(
        sorted
            .iter()
            .enumerate()
            .all(|(index, &value)| index == value)
    );
}
