//! Fixed prediction aggregation benchmark, comparable on both revisions.

use core::cell::Cell;
use core::convert::Infallible;
use core::num::NonZeroU32;
use std::hint::black_box;
use std::time::Instant;
use tyche_core::{Bagging, Bootstrap, Seed, SplitMix64, TrainableModel};

const MEMBERS: u32 = 8;
const REPEATS: u32 = 65_536;
const SAMPLES: usize = 9;

struct Fixed {
    next: Cell<u32>,
}

impl TrainableModel<f64> for Fixed {
    type Observation = ();
    type Input = ();
    type Fitted = f64;
    type Error = Infallible;

    fn fit(&self, _: &[()], _: &[usize]) -> Result<f64, Infallible> {
        let next = self.next.get();
        self.next.set(next + 1);
        Ok(f64::from(next))
    }

    fn predict(&self, fitted: &f64, (): &()) -> Result<f64, Infallible> {
        Ok(*fitted)
    }
}

fn main() {
    let model = Fixed { next: Cell::new(0) };
    let design = Bootstrap::<SplitMix64>::new(1, 1).expect("positive");
    let bag = Bagging::new(design, NonZeroU32::new(MEMBERS).expect("positive"))
        .fit(&model, Seed::new(17), &[()])
        .expect("fit");
    // Independent mean of integers 0..7 is 7/2.
    assert_eq!(
        bag.predict(&()).expect("finite").to_bits(),
        3.5_f64.to_bits()
    );
    let batch = || {
        for _ in 0..REPEATS {
            let _ = black_box(black_box(&bag).predict(&()).expect("finite"));
        }
    };
    batch();
    let mut times = [0_u128; SAMPLES];
    for time in &mut times {
        let start = Instant::now();
        batch();
        *time = start.elapsed().as_nanos();
    }
    times.sort_unstable();
    assert_eq!(model.next.get(), MEMBERS);
    println!(
        "predictions={} members={MEMBERS} ns_min={} ns_median={} ns_max={} samples={times:?}",
        REPEATS,
        times[0],
        times[SAMPLES / 2],
        times[SAMPLES - 1]
    );
}
