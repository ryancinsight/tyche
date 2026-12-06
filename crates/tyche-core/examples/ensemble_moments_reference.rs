//! Checked ensemble reduction and native comparative timing.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::{Ensemble, PopulationVariance, SampleVariance};

const ROWS: usize = 4096;
const BATCHES: usize = 128;
const SAMPLES: usize = 9;

fn timings(name: &str, batch: impl Fn()) {
    batch();
    let mut times = [0_u128; SAMPLES];
    for elapsed in &mut times {
        let start = Instant::now();
        batch();
        *elapsed = start.elapsed().as_nanos();
    }
    times.sort_unstable();
    println!(
        "{name} rows={} ns_min={} ns_median={} ns_max={} samples={times:?}",
        ROWS * BATCHES,
        times[0],
        times[SAMPLES / 2],
        times[SAMPLES - 1],
    );
}

fn main() {
    let fixture = [10_000_001.0_f32, 10_000_002.0, 10_000_003.0];
    let moments = Ensemble::new(&fixture).moments().expect("finite");
    assert_eq!(
        moments.mean().expect("defined").to_bits(),
        10_000_002.0_f32.to_bits()
    );
    assert!(
        (moments.variance::<SampleVariance>().expect("defined") - 1.0).abs() <= 8.0 * f32::EPSILON
    );
    let values: Vec<f64> = (0..ROWS)
        .map(|i| if i % 2 == 0 { -1.0 } else { 1.0 })
        .collect();
    let checked = Ensemble::new(&values).moments().expect("finite");
    assert!((checked.variance::<PopulationVariance>().expect("defined") - 1.0).abs() < 1e-10);
    timings("checked ensemble", || {
        for _ in 0..BATCHES {
            let _ = black_box(Ensemble::new(black_box(&values)).moments().expect("finite"));
        }
    });
    println!("state_bytes checked={}", size_of_val(&checked));
}
