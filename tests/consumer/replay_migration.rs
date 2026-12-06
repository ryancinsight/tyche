//! External consumer fixture: refuse to replay a mismatched stream version.
use tyche_core::{Bootstrap, Categorical, CategoryCount, Seed, SplitMix64};

fn main() {
    let recorded: u32 = std::env::args()
        .nth(1)
        .expect("recorded stream version")
        .parse()
        .expect("integer stream version");
    assert_eq!(
        recorded,
        SplitMix64::VERSION.get(),
        "replay version mismatch"
    );
    let expected = match recorded {
        1 => (1_234_295_021_980_459_391_usize, 7_914_428_488_900_295_906_usize),
        2 => (2_750_462_919_795_057_047_usize, 2_494_861_941_575_547_588_usize),
        _ => panic!("unsupported fixture version"),
    };
    let seed = Seed::new(0x5459_4348_455F_4247);
    let bound = (1_usize << 63) + 1;
    let bootstrap = Bootstrap::<SplitMix64>::new(bound, 4096).expect("positive sizes");
    let categorical = Categorical::<SplitMix64>::new(CategoryCount::new(bound).expect("positive count"));
    let actual = (bootstrap.at(seed, 0, 1), categorical.at(seed, 0).get());
    assert_eq!(actual, expected);
    println!("stream={recorded} bootstrap={} categorical={}", actual.0, actual.1);
}
