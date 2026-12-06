//! Independent dyadic reference and descriptive mean-only timings.

use std::hint::black_box;
use std::time::Instant;
use tyche_core::{CheckedMean, CheckedMoments};

fn main() -> Result<(), tyche_core::CovarianceError> {
    let mut mean = CheckedMean::new();
    mean.update(0.0_f64)?;
    mean.update(2.0_f64.powi(600))?;
    assert_eq!(mean.mean()?.to_bits(), 2.0_f64.powi(599).to_bits());

    let mut mean_times = [0.0; 9];
    let mut moments_times = [0.0; 9];
    for (mean_time, moments_time) in mean_times.iter_mut().zip(&mut moments_times) {
        let start = Instant::now();
        let mut m = CheckedMean::new();
        for i in 0..524_288_u32 {
            m.update(black_box(f64::from(i % 16)))?;
        }
        black_box(m.mean()?);
        *mean_time = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let mut m = CheckedMoments::new();
        for i in 0..524_288_u32 {
            m.update(black_box(f64::from(i % 16)))?;
        }
        black_box(m.mean()?);
        *moments_time = start.elapsed().as_secs_f64();
    }
    mean_times.sort_by(f64::total_cmp);
    moments_times.sort_by(f64::total_cmp);
    println!("mean-only seconds: {mean_times:?}; checked moments seconds: {moments_times:?}");
    println!(
        "median seconds: {} / {}; state bytes: {} / {}",
        mean_times[4],
        moments_times[4],
        size_of::<CheckedMean<f64>>(),
        size_of::<CheckedMoments<f64>>()
    );
    Ok(())
}
