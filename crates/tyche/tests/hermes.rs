//! Verify replay independently of block width and execution order.
#![cfg(feature = "hermes")]
use mnemosyne::counting::{AllocationDelta, CountingAllocator, measure};
use std::alloc::System;
use tyche::{Exponential, HermesSampler, Seed, SplitMix64, StandardNormal, StreamExhausted};

#[global_allocator]
static ALLOCATOR: CountingAllocator<System> = CountingAllocator::new(System);

macro_rules! verify {
    ($t:ty) => {{
        type H = HermesSampler<$t, SplitMix64>;
        type N = StandardNormal<$t, SplitMix64>;
        let law = Exponential::<$t>::new(2.5).expect("valid fixture");
        for (seed, first, draw) in [
            (0, 0, 0),
            (42, 7, 11),
            (u64::MAX, u64::MAX - 8192, u64::MAX),
        ] {
            let seed = Seed::new(seed);
            for n in [0, 1, 7, 15, 16, 17, 31, 32, 63, 127, 128, 129, 257, 8193] {
                let mut pairs = vec![[0.; 2]; n];
                let mut single = vec![0.; n];
                let mut exp = vec![0.; n];
                let ((), delta) = measure(|| {
                    H::fill_pairs(seed, first, draw, &mut pairs).expect("valid fixture");
                    H::fill_normal(seed, first, draw, &mut single).expect("valid fixture");
                    H::fill_exponential(&law, seed, first, draw, &mut exp).expect("valid fixture");
                });
                assert_eq!(delta, AllocationDelta::default());
                for i in 0..n {
                    let index = first + i as u64;
                    assert_eq!(
                        pairs[i].map(<$t>::to_bits),
                        N::pair_at(seed, index, draw).map(<$t>::to_bits)
                    );
                    assert_eq!(single[i].to_bits(), N::at(seed, index, draw).to_bits());
                    assert_eq!(
                        exp[i].to_bits(),
                        law.sample_at::<SplitMix64>(seed, index, draw).to_bits()
                    );
                }
                for (block, part) in pairs.chunks_mut(29).enumerate().rev() {
                    let start = first + (block * 29) as u64;
                    part.fill([0.; 2]);
                    H::fill_pairs(seed, start, draw, part).expect("valid fixture");
                    for (i, value) in part.iter().enumerate() {
                        assert_eq!(
                            value.map(<$t>::to_bits),
                            N::pair_at(seed, start + i as u64, draw).map(<$t>::to_bits)
                        );
                    }
                }
            }
            let mut pairs = [[7.; 2]; 2];
            let mut values = [7.; 2];
            assert_eq!(
                H::fill_pairs(seed, u64::MAX, draw, &mut pairs),
                Err(StreamExhausted)
            );
            assert_eq!(
                H::fill_normal(seed, u64::MAX, draw, &mut values),
                Err(StreamExhausted)
            );
            assert_eq!(
                H::fill_exponential(&law, seed, u64::MAX, draw, &mut values),
                Err(StreamExhausted)
            );
            assert_eq!(
                pairs.map(|p| p.map(<$t>::to_bits)),
                [[<$t>::to_bits(7.); 2]; 2]
            );
            assert_eq!(values.map(<$t>::to_bits), [<$t>::to_bits(7.); 2]);
        }
    }};
}

#[test]
fn replay_and_zero_allocations() {
    verify!(f32);
    verify!(f64);
}
