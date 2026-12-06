//! Exact translation-sensitive squared correlation and descriptive throughput.
use std::hint::black_box;
use std::time::Instant;
use tyche_core::CorrelationScreening;

fn main() {
    let origin = 1.0_f64 / f64::EPSILON;
    let mut screening = CorrelationScreening::<f64, 1>::new();
    for (x, y) in [
        (0.0, origin),
        (1.0, origin + 1.0),
        (0.0, origin + 1.0),
        (1.0, origin + 1.0),
    ] {
        screening.update(&[x], y).expect("finite observation");
    }
    let value = screening.report().expect("defined").squared_correlations()[0];
    if std::env::var_os("TYCHE_BENCH_ONLY").is_none() {
        assert!(
            (value - 1.0 / 3.0).abs() <= 8.0 * f64::EPSILON,
            "analytic index: {value}"
        );
    }
    let mut times = [0.0_f64; 9];
    for elapsed in &mut times {
        let start = Instant::now();
        let mut state = CorrelationScreening::<f64, 8, 4>::new();
        for i in 0..524_288_i32 {
            let x = f64::from(i % 127);
            let parameters =
                core::array::from_fn(|j| x + f64::from(u32::try_from(j).expect("small")));
            let responses = [x, -x, x * 2.0, x * 3.0];
            state
                .update_outputs(black_box(&parameters), black_box(&responses))
                .expect("finite row");
        }
        let _ = black_box(state.report().expect("defined"));
        *elapsed = start.elapsed().as_secs_f64() * 1e3;
    }
    times.sort_by(f64::total_cmp);
    println!(
        "median_ms={} state_bytes={}",
        times[4],
        size_of::<CorrelationScreening<f64, 8, 4>>()
    );
}
