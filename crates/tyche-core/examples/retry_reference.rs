//! Known answers and descriptive throughput for the bounded retry schedule.

#[cfg(target_pointer_width = "64")]
use std::{hint::black_box, time::Instant};
#[cfg(target_pointer_width = "64")]
use tyche_core::{Bootstrap, Categorical, CategoryCount, Seed, SplitMix64};

#[cfg(target_pointer_width = "64")]
const SEED: Seed = Seed::new(0x5459_4348_455F_4247);

#[cfg(target_pointer_width = "64")]
fn measure(population: usize) {
    const ROWS: u64 = 524_288;
    let design = Bootstrap::<SplitMix64>::new(population, 4096).expect("positive sizes");
    let batch = || {
        let mut checksum = 0_usize;
        for draw in 0..ROWS {
            checksum = checksum.wrapping_add(design.at(black_box(SEED), 0, black_box(draw)));
        }
        black_box(checksum)
    };
    let _ = batch();
    let mut timings = [0_u128; 9];
    for time in &mut timings {
        let start = Instant::now();
        let _ = batch();
        *time = start.elapsed().as_nanos();
    }
    timings.sort_unstable();
    println!(
        "population={population} rows={ROWS} state_bytes={} ns_min={} ns_median={} ns_max={} samples={timings:?}",
        std::mem::size_of_val(&design),
        timings[0],
        timings[4],
        timings[8],
    );
}

#[cfg(target_pointer_width = "64")]
fn main() {
    let population = (1_usize << 63) + 1;
    if !std::env::args().any(|arg| arg == "--measure-only") {
        let design = Bootstrap::<SplitMix64>::new(population, 4096).expect("positive sizes");
        let sampler = Categorical::<SplitMix64>::new(
            CategoryCount::new(population).expect("positive count"),
        );
        assert_eq!(design.at(SEED, 0, 1), 2_750_462_919_795_057_047);
        assert_eq!(sampler.at(SEED, 0).get(), 2_494_861_941_575_547_588);
    }
    measure(32);
    measure(population);
}

#[cfg(not(target_pointer_width = "64"))]
fn main() {
    println!("The rejecting-population fixture requires 64-bit usize.");
}
