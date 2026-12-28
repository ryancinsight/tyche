//! Contract regressions for distribution fills.

use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{
    Beta, Categorical, CategoryCount, ChiSquared, DiscreteImportance, Exponential, Gamma,
    SampleStream, Seed, SplitMix64 as A, StandardNormal, StreamExhausted, StudentT, Uniform,
    WeightedCategorical,
};

const SEED: Seed = Seed::new(42);

fn replay<T: Copy, B: Eq + core::fmt::Debug, F: Fn(u64) -> T>(
    stream: impl Fn(u64) -> SampleStream<F>,
    at: impl Fn(u64) -> T,
    bits: impl Fn(T) -> B,
) {
    let mut one = vec![at(0); 8193];
    let mut pieces = one.clone();
    let ((), counts) = measure(|| {
        stream(17).fill_slice(&mut one).expect("range");
        let mut cursor = stream(17);
        cursor.fill_slice(&mut []).expect("empty");
        for part in pieces.chunks_mut(31) {
            cursor.fill_slice(part).expect("chunk");
        }
        assert_eq!(cursor.position(), Some(8210));
        // Out-of-order independently restarted shards include the partial block.
        for (block, part) in pieces.chunks_mut(511).enumerate().rev() {
            let start = 17 + (block * 511) as u64;
            for (offset, &value) in part.iter().enumerate() {
                assert_eq!(bits(value), bits(at(start + offset as u64)));
            }
            stream(start).fill_slice(part).expect("shard");
        }
    });
    assert_eq!(counts, AllocationDelta::default());
    for (actual, expected) in pieces.into_iter().zip(one) {
        assert_eq!(bits(actual), bits(expected));
    }
}

macro_rules! check_precision {
    ($t:ty) => {{
        type N = StandardNormal<$t, A>;
        let draw = u64::MAX;
        replay(
            |i| N::stream(SEED, i, draw),
            |i| N::at(SEED, i, draw),
            <$t>::to_bits,
        );
        replay(
            |i| N::pair_stream(SEED, i, draw),
            |i| {
                let pair = N::pair_at(SEED, i, draw);
                assert_eq!(pair[0].to_bits(), N::at(SEED, i, draw).to_bits());
                pair
            },
            |p| p.map(<$t>::to_bits),
        );
        replay(
            |i| N::ziggurat_stream(SEED, i, draw),
            |i| N::ziggurat_at(SEED, i, draw),
            <$t>::to_bits,
        );
        let exp = Exponential::<$t>::new(2.5).expect("rate");
        replay(
            |i| exp.ziggurat_stream::<A>(SEED, i, draw),
            |i| exp.ziggurat_at::<A>(SEED, i, draw),
            <$t>::to_bits,
        );
        macro_rules! law {
            ($dist:expr) => {{
                let law = $dist;
                replay(
                    |i| law.stream::<A>(SEED, i, draw),
                    |i| law.sample_at::<A>(SEED, i, draw),
                    <$t>::to_bits,
                );
            }};
        }
        law!(exp);
        law!(Uniform::new(-3.0, 8.0).expect("interval"));
        law!(Beta::new(0.2, 2.0).expect("shapes"));
        law!(Gamma::new(0.8, 1.5).expect("shape and scale"));
        law!(StudentT::new(1.75).expect("degrees"));
        law!(ChiSquared::new(5.0).expect("degrees"));
    }};
}

#[test]
fn fills_replay_without_allocation() {
    check_precision!(f32);
    check_precision!(f64);
}

#[test]
fn discrete_fills_borrow_the_original_weights() {
    let mass = [2.0_f64, 3.0, 0.0, 4.0];
    let cat = Categorical::<A>::new(CategoryCount::new(4).expect("positive"));
    let weighted = WeightedCategorical::<_, A>::new(&mass[..]).expect("masses");
    let importance = DiscreteImportance::<_, A>::new(&mass[..], &mass[..]).expect("support");
    replay(|i| cat.stream(SEED, i), |i| cat.at(SEED, i), |x| x);
    replay(
        |i| weighted.stream(SEED, i),
        |i| weighted.at(SEED, i),
        |x| x,
    );
    replay(
        |i| importance.stream(SEED, i),
        |i| importance.at(SEED, i),
        |x| (x.category(), x.likelihood_ratio().to_bits()),
    );
}

#[test]
fn exhaustion_is_atomic_and_max_is_usable() {
    type N = StandardNormal<f64, A>;
    let mut cursor = N::ziggurat_stream(SEED, u64::MAX - 1, 7);
    let mut output = [8.0; 3];
    assert_eq!(cursor.fill_slice(&mut output), Err(StreamExhausted));
    assert_eq!(output.map(f64::to_bits), [8.0_f64.to_bits(); 3]);
    assert_eq!(cursor.position(), Some(u64::MAX - 1));
    cursor.fill_slice(&mut output[..2]).expect("last two");
    assert_eq!(
        output[1].to_bits(),
        N::ziggurat_at(SEED, u64::MAX, 7).to_bits()
    );
    assert_eq!(cursor.position(), None);
    cursor.fill_slice(&mut []).expect("empty");
    assert_eq!(cursor.fill_slice(&mut output[2..]), Err(StreamExhausted));
    assert_eq!(output[2].to_bits(), 8.0_f64.to_bits());
}

#[test]
fn strip_replay_vectors() {
    // Interior, wedge, rejected proposal, repeated rejection, and both tails.
    for (i, bits) in [
        (0, 0xbfec_4c21_0fda_fa36),
        (87, 0x4002_dc9b_c7a3_f467),
        (92, 0xbff2_c0c2_0972_0631),
        (6277, 0xbff6_595e_59f0_cab0),
        (1347, 0x4012_0128_8a43_8e6e),
        (4224, 0xc010_aadd_2edf_17f6),
    ] {
        assert_eq!(
            StandardNormal::<f64, A>::ziggurat_at(SEED, i, 0).to_bits(),
            bits
        );
    }
    let law = Exponential::<f64>::new(1.0).expect("rate");
    for (i, bits) in [
        (0, 0x3fe7_e4b4_3dfa_2485),
        (119, 0x3fc2_1864_1e5a_66f2),
        (17, 0x3fb6_c083_5af1_1b89),
        (5545, 0x401f_5b30_48e9_76f4),
    ] {
        assert_eq!(law.ziggurat_at::<A>(SEED, i, 0).to_bits(), bits);
    }
}

#[test]
fn extreme_parameters_avoid_intermediate_nan() {
    let beta = Beta::new(f64::MIN_POSITIVE, f64::MIN_POSITIVE).expect("normal shapes");
    let wide = Uniform::new(-f64::MAX, f64::MAX).expect("finite ends");
    let heavy = StudentT::new(f64::MIN_POSITIVE).expect("positive");
    let mut ends = [false; 2];
    for i in 0..512 {
        let x = beta.sample_at::<A>(SEED, i, 1);
        assert!((0.0..=1.0).contains(&x));
        ends[usize::from(x > 0.5)] = true;
        assert!(wide.sample_at::<A>(SEED, i, 1).is_finite());
        assert!(!heavy.sample_at::<A>(SEED, i, 1).is_nan());
    }
    assert!(ends[0] && ends[1]);
}

#[test]
fn nonzero_draw_replay_vectors() {
    let seed = Seed::new(0xfeed_beef);
    let (i, d) = (181, 239);
    macro_rules! check {
        ($dist:expr,$bits:expr) => {
            assert_eq!(
                $dist
                    .expect("parameters")
                    .sample_at::<A>(seed, i, d)
                    .to_bits(),
                $bits
            );
        };
    }
    check!(Gamma::<f64>::new(2.5, 1.75), 0x4015_42c3_1956_6891);
    check!(Uniform::<f64>::new(-3.0, 7.0), 0xbfbb_de82_0dc7_cdc0);
    check!(Beta::<f64>::new(2.0, 5.0), 0x3f9c_3468_d229_8a59);
    check!(ChiSquared::<f64>::new(5.0), 0x4007_5839_59a9_e9b3);
    check!(StudentT::<f64>::new(16.0), 0x3fe5_9fd2_cffd_12ca);
    check!(Exponential::<f64>::new(1.0), 0x3fc5_5ce3_2f19_c89c);
    let exp = Exponential::<f64>::new(1.0).expect("rate");
    assert_eq!(
        exp.ziggurat_at::<A>(seed, i, d).to_bits(),
        0x3fc3_5480_6b26_4188
    );
    assert_eq!(
        StandardNormal::<f64, A>::ziggurat_at(seed, i, d).to_bits(),
        0xbff3_1df1_9785_0194
    );
}
