//! Standalone archive and registry probe. This uses only the public Core API.
use tyche_core::{Exponential, HermesSampler, Seed, SplitMix64, StandardNormal};

fn main() {
    macro_rules! check {
        ($t:ty) => {{
            type S = HermesSampler<$t, SplitMix64>;
            type N = StandardNormal<$t, SplitMix64>;
            let seed = Seed::new(42);
            let law = Exponential::<$t>::new(2.5).expect("positive rate");
            let mut pairs = [[0.; 2]; 257];
            let mut single = [0.; 257];
            let mut exp = [0.; 257];
            for block in 0..256 {
                let first = 7 + block * 257;
                S::fill_pairs(seed, first, 11, &mut pairs).expect("valid range");
                S::fill_normal(seed, first, 11, &mut single).expect("valid range");
                S::fill_exponential(&law, seed, first, 11, &mut exp).expect("valid range");
                for i in 0..pairs.len() {
                    let index = first + i as u64;
                    assert_eq!(
                        pairs[i].map(<$t>::to_bits),
                        N::pair_at(seed, index, 11).map(<$t>::to_bits)
                    );
                    assert_eq!(single[i].to_bits(), N::at(seed, index, 11).to_bits());
                    assert_eq!(
                        exp[i].to_bits(),
                        law.sample_at::<SplitMix64>(seed, index, 11).to_bits()
                    );
                }
            }
            println!("{} matched at {} addresses", stringify!($t), 256 * 257);
        }};
    }
    check!(f32);
    check!(f64);
}
