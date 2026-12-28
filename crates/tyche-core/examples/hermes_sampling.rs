//! Compare the original direct and bulk APIs with the optional Hermes path.
//! See `scripts/qualify_hermes.py` for the binary replay and timing checks.
use mnemosyne::counting::{AllocationDelta, CountingAllocator, measure};
use std::{
    alloc::System,
    hint::black_box,
    io::{self, Write},
    time::Instant,
};
use tyche_core::{Exponential, HermesSampler, Seed, SplitMix64, StandardNormal};

#[global_allocator]
static ALLOCATOR: CountingAllocator<System> = CountingAllocator::new(System);
const N: usize = 1_000_000;
type Normal = StandardNormal<f64, SplitMix64>;
type H = HermesSampler<f64, SplitMix64>;

#[inline(never)]
fn direct(seed: Seed, out: &mut [f64]) {
    for (i, p) in out.as_chunks_mut::<2>().0.iter_mut().enumerate() {
        *p = Normal::pair_at(seed, i as u64, 0);
    }
}

#[inline(never)]
fn compatibility(seed: Seed, out: &mut [f64]) {
    Normal::pair_stream(seed, 0, 0)
        .fill_slice(out.as_chunks_mut::<2>().0)
        .expect("valid fixture");
}

#[inline(never)]
fn dispatched(seed: Seed, out: &mut [f64]) {
    H::fill_pairs(seed, 0, 0, out.as_chunks_mut::<2>().0).expect("valid fixture");
}

fn timing() {
    let mut out = vec![0.; N];
    let law = Exponential::<f64>::new(1.).expect("valid fixture");
    let orders = [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
        [1, 0, 2],
        [0, 2, 1],
    ];
    for round in 0..54 {
        let seed = black_box(Seed::new(42 + round as u64));
        let [a, b, c] = orders[round % 6];
        let others = if round % 2 == 0 {
            [3, 4, 5, 6]
        } else {
            [6, 5, 4, 3]
        };
        for method in [a, b, c].into_iter().chain(others) {
            let (elapsed, delta) = measure(|| {
                let dst = black_box(&mut out[..]);
                let start = Instant::now();
                match method {
                    0 => direct(seed, dst),
                    1 => compatibility(seed, dst),
                    2 => dispatched(seed, dst),
                    3 => Normal::stream(seed, 0, 0)
                        .fill_slice(dst)
                        .expect("valid fixture"),
                    4 => H::fill_normal(seed, 0, 0, dst).expect("valid fixture"),
                    5 => law
                        .stream::<SplitMix64>(seed, 0, 0)
                        .fill_slice(dst)
                        .expect("valid fixture"),
                    _ => H::fill_exponential(&law, seed, 0, 0, dst).expect("valid fixture"),
                }
                black_box(dst);
                start.elapsed().as_nanos()
            });
            assert_eq!(delta, AllocationDelta::default());
            println!("time,{round},{method},{elapsed}");
        }
    }
}

fn samples(reference: bool) -> io::Result<()> {
    let mut dst = io::BufWriter::new(io::stdout().lock());
    let seed = Seed::new(42);
    macro_rules! emit {
        ($t:ty) => {{
            type Sampler = HermesSampler<$t, SplitMix64>;
            type Scalar = StandardNormal<$t, SplitMix64>;
            let mut out = vec![0.; N];
            let law = Exponential::<$t>::new(1.).expect("valid fixture");
            for method in 0..3 {
                match (reference, method) {
                    (true, 0) => {
                        Scalar::pair_stream(seed, 7, 11).fill_slice(out.as_chunks_mut::<2>().0)
                    }
                    (true, 1) => Scalar::stream(seed, 7, 11).fill_slice(&mut out),
                    (true, _) => law.stream::<SplitMix64>(seed, 7, 11).fill_slice(&mut out),
                    (false, 0) => Sampler::fill_pairs(seed, 7, 11, out.as_chunks_mut::<2>().0),
                    (false, 1) => Sampler::fill_normal(seed, 7, 11, &mut out),
                    (false, _) => Sampler::fill_exponential(&law, seed, 7, 11, &mut out),
                }
                .expect("valid fixture");
                for value in &out {
                    dst.write_all(&value.to_le_bytes())?;
                }
            }
        }};
    }
    emit!(f32);
    emit!(f64);
    dst.flush()
}

fn main() -> io::Result<()> {
    match std::env::args().nth(1).as_deref() {
        Some("reference") => samples(true),
        Some("samples") => samples(false),
        _ => {
            timing();
            Ok(())
        }
    }
}
