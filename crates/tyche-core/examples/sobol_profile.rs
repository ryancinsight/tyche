//! Same-process medians for fixed, runtime and row-major Sobol generation.

use std::hint::black_box;
use std::num::NonZeroU32;
use std::time::Instant;
use tyche_core::{
    Design, DigitalShift, Owen, RuntimeSobol, Seed, Sobol, SobolDimensions, SobolRange,
    SobolScramble, SplitMix64, Unscrambled,
};

fn median(mut run: impl FnMut(), repeats: u32) -> f64 {
    let mut times = [0.0; 11];
    run();
    for time in &mut times {
        let start = Instant::now();
        for _ in 0..repeats {
            run();
        }
        *time = start.elapsed().as_secs_f64() * 1e9 / f64::from(repeats);
    }
    times.sort_by(f64::total_cmp);
    times[5]
}

fn profile<const D: usize, S: SobolScramble>(name: &str, policy: S, repeats: u32) {
    let count = NonZeroU32::new(4_096).expect("positive");
    let span = SobolRange::new(1, count).expect("bounded range");
    let fixed = Sobol::<D, _>::new(span, policy).expect("supported width");
    let runtime = RuntimeSobol::new(SobolDimensions::new(D).expect("width"), span, policy);
    let mut point = [0.0; D];
    let mut matrix = vec![0.0; 4_096 * D];
    let mut index = 0;
    let fixed_ns = median(
        || {
            index = (index + 1) % 4_096;
            fixed
                .sample_unit_into(black_box(index), black_box(&mut point))
                .expect("fixed");
            black_box(&point);
        },
        repeats,
    );
    let runtime_ns = median(
        || {
            index = (index + 1) % 4_096;
            runtime
                .sample_unit_slice_into(black_box(index), black_box(&mut point))
                .expect("runtime");
            black_box(&point);
        },
        repeats,
    );
    let row_ns = median(
        || {
            runtime
                .sample_unit_rows_into(black_box(&mut matrix))
                .expect("rows");
            black_box(&matrix);
        },
        (repeats / 4_096).max(1),
    ) / 4_096.0;
    println!("{name} d={D} ns/point fixed={fixed_ns:.3} runtime={runtime_ns:.3} rows={row_ns:.3}");
}

fn main() {
    let seed = Seed::new(71);
    profile::<3, _>("shift", DigitalShift::<SplitMix64>::new(seed), 1_048_576);
    if std::env::args().any(|arg| arg == "--wide") {
        profile::<4, _>("plain", Unscrambled, 262_144);
        profile::<4, _>("owen", Owen::<SplitMix64>::new(seed), 32_768);
        profile::<1_024, _>("plain", Unscrambled, 4_096);
        profile::<1_024, _>("owen", Owen::<SplitMix64>::new(seed), 4_096);
    }
}
