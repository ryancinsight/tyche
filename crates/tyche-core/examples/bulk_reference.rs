//! Release qualification. Pass "samples" to emit consecutive little-endian
//! binary64 arrays in CASES order for `scripts/check_bulk.py`.

use mnemosyne::counting::{AllocationDelta, CountingAllocator, measure};
use std::{
    alloc::System,
    hint::black_box,
    io::{self, Write},
    time::Instant,
};
use tyche_core::{
    Beta, ChiSquared, Exponential, Gamma, Seed, SplitMix64, StandardNormal, StudentT, Uniform,
};

#[global_allocator]
static ALLOCATOR: CountingAllocator<System> = CountingAllocator::new(System);

type N = StandardNormal<f64, SplitMix64>;
const SIZE: usize = 1_000_000;
const CASES: [&str; 14] = [
    "box_single",
    "box_pair",
    "zig_normal",
    "zig_exp",
    "inv_exp",
    "uniform",
    "gamma",
    "gamma_small",
    "beta",
    "beta_small",
    "student",
    "chi",
    "direct_single",
    "direct_pair",
];

fn fill(case: &str, seed: Seed, out: &mut [f64]) {
    macro_rules! run {
        ($stream:expr) => {
            $stream.fill_slice(out).expect("valid range")
        };
    }
    macro_rules! law {
        ($dist:expr) => {
            run!(
                $dist
                    .expect("valid parameters")
                    .stream::<SplitMix64>(seed, 0, 0)
            )
        };
    }
    match case {
        "direct_single" => {
            for (index, x) in out.iter_mut().enumerate() {
                *x = N::at(seed, index as u64, 0);
            }
        }
        "direct_pair" => {
            for (index, pair) in out.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                *pair = N::pair_at(seed, index as u64, 0);
            }
        }
        "box_single" => run!(N::stream(seed, 0, 0)),
        "box_pair" => N::pair_stream(seed, 0, 0)
            .fill_slice(out.as_chunks_mut::<2>().0)
            .expect("valid range"),
        "zig_normal" => run!(N::ziggurat_stream(seed, 0, 0)),
        "zig_exp" => run!(
            Exponential::new(1.0)
                .expect("rate")
                .ziggurat_stream::<SplitMix64>(seed, 0, 0)
        ),
        "inv_exp" => law!(Exponential::new(1.0)),
        "uniform" => law!(Uniform::new(-3.0, 7.0)),
        "gamma" => law!(Gamma::new(2.5, 1.75)),
        "gamma_small" => law!(Gamma::new(0.35, 2.0)),
        "beta" => law!(Beta::new(2.0, 5.0)),
        "beta_small" => law!(Beta::new(0.3, 0.7)),
        "student" => law!(StudentT::new(16.0)),
        "chi" => law!(ChiSquared::new(5.0)),
        _ => unreachable!(),
    }
}

// Include f32 at a nonzero draw and cross multiple odd chunk boundaries.
fn single_precision(mut writer: impl Write) -> io::Result<()> {
    type Single = StandardNormal<f32, SplitMix64>;
    let seed = Seed::new(42);
    let mut values = vec![0.0_f32; SIZE];
    let mut pairs = Single::pair_stream(seed, 7, 11);
    let ((), counts) = measure(|| {
        for chunk in values.as_chunks_mut::<2>().0.chunks_mut(257) {
            pairs.fill_slice(chunk).expect("valid pair range");
        }
    });
    assert_eq!(counts, AllocationDelta::default());
    for &value in &values {
        writer.write_all(&value.to_le_bytes())?;
    }
    let mut fast = Single::ziggurat_stream(seed, 7, 11);
    let ((), counts) = measure(|| {
        for chunk in values.chunks_mut(257) {
            fast.fill_slice(chunk).expect("valid range");
        }
    });
    assert_eq!(counts, AllocationDelta::default());
    for &value in &values {
        writer.write_all(&value.to_le_bytes())?;
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    let mode = std::env::args().nth(1);
    if mode.as_deref() == Some("samples32") {
        return single_precision(stdout);
    }
    let mut buf = vec![0.0; SIZE];
    let samples = mode.as_deref() == Some("samples");
    for run in 0..if samples { 1 } else { 18 } {
        for j in 0..CASES.len() {
            let case = CASES[(j + run) % CASES.len()];
            if samples && case.starts_with("direct_") {
                continue;
            }
            let seed = black_box(Seed::new(42));
            let (elapsed, counts) = measure(|| {
                let start = Instant::now();
                fill(case, seed, black_box(&mut buf));
                black_box(&buf);
                start.elapsed()
            });
            assert_eq!(counts, AllocationDelta::default());
            if samples {
                for &x in &buf {
                    stdout.write_all(&x.to_le_bytes())?;
                }
            } else {
                if run == 0 {
                    eprintln!("{case} {counts:?}");
                }
                writeln!(stdout, "{run},{case},{:.6}", elapsed.as_secs_f64() * 1000.0)?;
            }
        }
    }
    Ok(())
}
