//! Release throughput qualification for shared hard information histograms.

use std::hint::black_box;
use std::time::Instant;

use tyche_core::statistics::information::{hard_histogram, hard_pair_entropies};

fn measure<T>(mut run: impl FnMut() -> T) -> [f64; 7] {
    for _ in 0..3 {
        black_box(run());
    }
    let mut timings = [0.0; 7];
    for time in &mut timings {
        let start = Instant::now();
        let output = black_box(run());
        *time = start.elapsed().as_secs_f64();
        drop(output);
    }
    timings.sort_by(f64::total_cmp);
    timings
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    const N: u32 = 1 << 20;
    for bins in [32_usize, 256, 1024] {
        for workload in [
            "correlated",
            "independent",
            "constant",
            "synthetic_intensity",
        ] {
            let mut first = Vec::with_capacity(usize::try_from(N)?);
            let mut second = Vec::with_capacity(usize::try_from(N)?);
            for i in 0..N {
                // Odd multiplication permutes the complete 20-bit domain.
                let permuted = i.wrapping_mul(65537) & (N - 1);
                let x = u16::try_from(permuted & 1023)?;
                let y = u16::try_from(permuted >> 10)?;
                let (x, y) = match workload {
                    "correlated" => (x, 1023 - x),
                    "independent" => (x, y),
                    "constant" => (x, 0),
                    _ => (x / 4 + y / 8, y / 2 + x / 8),
                };
                first.push(f32::from(x));
                second.push(f32::from(y));
            }
            let channels = [first.as_slice(), second.as_slice()];
            let histogram = hard_histogram(&channels, bins)?;
            let occupied = histogram.iter().filter(|&&p| p > 0.0).count();
            let result = hard_pair_entropies(&first, &second, bins)?;
            let mi = result.first + result.second - result.joint;
            assert!(mi.is_finite());
            let single =
                measure(|| hard_histogram(black_box(&channels[..1]), bins).expect("valid"));
            let joint = measure(|| hard_histogram(black_box(&channels), bins).expect("valid"));
            let pair = measure(|| {
                hard_pair_entropies(black_box(&first), black_box(&second), bins).expect("valid")
            });
            for (operation, times) in [("single", single), ("joint", joint), ("pair", pair)] {
                println!(
                    "histogram_release,workload={workload},bins={bins},n={N},occupied={occupied},operation={operation},median_seconds={:.9},min_seconds={:.9},max_seconds={:.9},mi={mi:.15e}",
                    times[3], times[0], times[6]
                );
            }
        }
    }
    Ok(())
}
