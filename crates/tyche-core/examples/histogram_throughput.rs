//! Release throughput qualification for shared hard information histograms.

use std::hint::black_box;
use std::time::Instant;

use tyche_core::statistics::information::hard_histogram;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Deterministic uniform binary32 grid with balanced categories.
    let values: Vec<f32> = (0_u16..4096)
        .cycle()
        .take(1_048_576)
        .map(f32::from)
        .collect();
    let other: Vec<f32> = values.iter().rev().copied().collect();
    for bins in [32, 256, 1024] {
        for channels in [
            &[values.as_slice()][..],
            &[values.as_slice(), other.as_slice()][..],
        ] {
            let mut timings = [0.0; 7];
            for time in &mut timings {
                let start = Instant::now();
                let histogram = hard_histogram(black_box(channels), bins)?;
                *time = start.elapsed().as_secs_f64();
                assert!((histogram.iter().sum::<f64>() - 1.0).abs() < 1e-12);
                black_box(histogram);
            }
            timings.sort_by(f64::total_cmp);
            println!(
                "bins={bins} axes={} observations={} median_seconds={:.6}",
                channels.len(),
                values.len(),
                timings[3]
            );
        }
    }
    Ok(())
}
