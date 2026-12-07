//! Descriptive native benchmark of equivalent grouped bootstrap indices.

use core::mem::size_of;
use core::num::NonZeroUsize;
use std::{hint::black_box, time::Instant};
use tyche_core::sampling::StratifiedBootstrap;
use tyche_core::{Bootstrap, Seed, SplitMix64};

const ROWS: usize = 4096;
const REPLICATES: u64 = 128;
const SAMPLES: usize = 9;

fn timings(name: &str, mut run: impl FnMut()) {
    run();
    let mut durations = [0_u128; SAMPLES];
    for duration in &mut durations {
        let start = Instant::now();
        run();
        *duration = start.elapsed().as_nanos();
    }
    durations.sort_unstable();
    println!(
        "{name} replicates={REPLICATES} rows={ROWS} ns_min={} ns_median={} ns_max={} samples={durations:?}",
        durations[0],
        durations[SAMPLES / 2],
        durations[SAMPLES - 1]
    );
}

fn main() {
    let sizes = [512, 1024, 1536, 1024].map(|n| NonZeroUsize::new(n).expect("positive"));
    let design = StratifiedBootstrap::<SplitMix64>::new(&sizes).expect("valid");
    let reference = sizes.map(|n| Bootstrap::<SplitMix64>::new(n.get(), n.get()).expect("valid"));
    let mut output = vec![0; ROWS];
    let mut expected = vec![0; ROWS];
    let seed = Seed::new(17);

    let fill_reference = |replicate, slots: &mut [usize]| {
        let mut start = 0;
        for group in reference {
            let end = start + group.population_size();
            for (index, slot) in slots.iter_mut().enumerate().take(end).skip(start) {
                *slot = start + group.at(seed, replicate, u64::try_from(index).expect("fits"));
            }
            start = end;
        }
    };

    for replicate in [0, 1, u64::MAX] {
        design
            .fill_into(seed, replicate, &mut output)
            .expect("valid");
        fill_reference(replicate, &mut expected);
        assert_eq!(output, expected);
    }
    println!(
        "design_state_bytes={} reference_state_bytes={} output_bytes={}",
        size_of::<StratifiedBootstrap<'_, SplitMix64>>(),
        size_of::<[Bootstrap<SplitMix64>; 4]>(),
        ROWS * size_of::<usize>()
    );
    timings("explicit_grouped_reference", || {
        for replicate in 0..REPLICATES {
            fill_reference(black_box(replicate), &mut expected);
            let _ = black_box(&expected);
        }
    });
    timings("stratified", || {
        for replicate in 0..REPLICATES {
            design
                .fill_into(seed, black_box(replicate), &mut output)
                .expect("valid");
            let _ = black_box(&output);
        }
    });
}
