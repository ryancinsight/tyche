//! Analytic Morris sample reference and descriptive native timing.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::MorrisScreening;

const ROWS: u32 = 4096;
const BATCHES: u32 = 128;
const SAMPLES: usize = 9;

fn batch() {
    for _ in 0..BATCHES {
        let mut m = MorrisScreening::<f64, 1>::new();
        for i in 0..ROWS {
            let x = if i % 2 == 0 { -1.0 } else { 1.0 };
            m.update(black_box(&[x])).expect("valid effect");
        }
        let _ = black_box(m);
    }
}

fn main() {
    if !std::env::args().any(|arg| arg == "--timing-only") {
        let origin = 1.0_f32 / f32::EPSILON;
        let mut m = MorrisScreening::<f32, 1>::new();
        for x in [origin - 1.0, origin + 1.0] {
            m.update(&[x]).expect("valid effect");
        }
        let report = m.report().expect("two effects");
        assert_eq!(report.sigma()[0].to_bits(), 2.0_f32.sqrt().to_bits());
    }
    batch();
    let mut timings = [0_u128; SAMPLES];
    for t in &mut timings {
        let start = Instant::now();
        batch();
        *t = start.elapsed().as_nanos();
    }
    timings.sort_unstable();
    println!(
        "rows={} state_bytes={} ns_min={} ns_median={} ns_max={} samples={timings:?}",
        ROWS * BATCHES,
        size_of::<MorrisScreening<f64, 1>>(),
        timings[0],
        timings[SAMPLES / 2],
        timings[SAMPLES - 1]
    );
}
