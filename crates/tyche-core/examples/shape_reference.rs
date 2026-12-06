//! Dimensionless shape reference and descriptive native timing.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::statistics::sample_shape;

const SAMPLES: usize = 9;
const ROWS: usize = 4096;
const REPEATS: usize = 128;

fn ordinary_reference(values: &[f64]) -> (f64, f64) {
    let count = f64::from(u32::try_from(values.len()).expect("fixture length"));
    let mean = values.iter().sum::<f64>() / count;
    let (mut second, mut third, mut fourth) = (0.0, 0.0, 0.0);
    for &value in values {
        let deviation = value - mean;
        second += deviation.powi(2);
        third += deviation.powi(3);
        fourth += deviation.powi(4);
    }
    let variance = second / count;
    (
        third / count / variance.powf(1.5),
        fourth / count / variance.powi(2) - 3.0,
    )
}

fn timing(name: &str, batch: impl Fn()) {
    batch();
    let mut times = [0_u128; SAMPLES];
    for time in &mut times {
        let start = Instant::now();
        batch();
        *time = start.elapsed().as_nanos();
    }
    times.sort_unstable();
    println!(
        "{name} rows={ROWS} repeats={REPEATS} ns_min={} ns_median={} ns_max={} samples={times:?}",
        times[0],
        times[SAMPLES / 2],
        times[SAMPLES - 1]
    );
}

fn main() {
    let values = core::array::from_fn::<_, ROWS, _>(|i| {
        if i % 4 == 3 { 4.0 } else { 0.0 }
    });
    let exact_skewness = 2.0 / 3.0_f64.sqrt();
    let exact_excess = -2.0 / 3.0;
    let shape = sample_shape(&values).expect("finite");
    let ordinary = ordinary_reference(&values);
    for (skewness, excess) in [(shape.skewness(), shape.excess_kurtosis()), ordinary] {
        assert!((skewness - exact_skewness).abs() < 1e-10);
        assert!((excess - exact_excess).abs() < 1e-10);
    }
    timing("ordinary reference (not range checked)", || {
        for _ in 0..REPEATS {
            let _ = black_box(ordinary_reference(black_box(&values)));
        }
    });
    timing("checked normalized shape", || {
        for _ in 0..REPEATS {
            let _ = black_box(sample_shape(black_box(&values)).expect("finite"));
        }
    });
    println!(
        "shape_result_bytes={} input_bytes={}",
        size_of_val(&shape),
        size_of_val(&values)
    );
}
