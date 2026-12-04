//! Bagging a resample-mean model over deterministic bootstrap resamples.
//!
//! Every member fits the mean of its resample; the bagged prediction is
//! compared with an independent integer sum over the same `(seed, replicate,
//! draw)` addresses.

extern crate tyche_core;

use std::cell::Cell;
use std::convert::Infallible;
use std::num::NonZeroU32;

use tyche_core::{Bagging, Bootstrap, Seed, SplitMix64, TrainableModel};

/// Observations as small integers, so every resample sum is exact.
const DATA: [i32; 8] = [3, 1, 4, 1, 5, 9, 2, 6];
/// Resample size: a power of two, so dividing a resample sum by it is exact.
const RESAMPLE_SIZE: usize = 8;
const RESAMPLE_DIVISOR: f64 = 8.0;
const SEED: Seed = Seed::new(0x5459_4348_455F_4247);

/// Fits the mean of the resampled observations and counts its fits.
struct ResampleMean {
    fits: Cell<u32>,
}

impl TrainableModel<f64> for ResampleMean {
    type Observation = f64;
    type Input = ();
    type Fitted = f64;
    type Error = Infallible;

    fn fit(&self, observations: &[f64], resample: &[usize]) -> Result<f64, Infallible> {
        self.fits.set(self.fits.get() + 1);
        let total: f64 = resample.iter().map(|&index| observations[index]).sum();
        Ok(total / RESAMPLE_DIVISOR)
    }

    fn predict(&self, fitted: &f64, &(): &()) -> Result<f64, Infallible> {
        Ok(*fitted)
    }
}

/// Resample sum of one replicate, read one `Bootstrap::at` address at a time.
fn resample_sum(design: Bootstrap<SplitMix64>, replicate: u64) -> i32 {
    (0_u64..)
        .take(RESAMPLE_SIZE)
        .map(|draw| DATA[design.at(SEED, replicate, draw)])
        .sum()
}

/// Fit `members` members, check every retained state and return the bagged
/// prediction with the independent mean of all member sums.
fn bag(members: u32) -> (f64, f64) {
    let design = Bootstrap::<SplitMix64>::new(DATA.len(), RESAMPLE_SIZE).expect("positive sizes");
    let observations = DATA.map(f64::from);
    let model = ResampleMean { fits: Cell::new(0) };
    let bagged = Bagging::new(design, NonZeroU32::new(members).expect("positive"))
        .fit(&model, SEED, &observations)
        .expect("infallible model and matching population");
    assert_eq!(model.fits.get(), members, "one fit per member");

    let sums: Vec<i32> = (0..u64::from(members))
        .map(|replicate| resample_sum(design, replicate))
        .collect();
    let states: Vec<f64> = sums
        .iter()
        .map(|&sum| f64::from(sum) / RESAMPLE_DIVISOR)
        .collect();
    assert_eq!(bagged.fitted_members(), states.as_slice());

    let predicted = bagged.predict(&()).expect("infallible model");
    assert_eq!(model.fits.get(), members, "prediction never refits");
    let total: i32 = sums.iter().sum();
    let mean = f64::from(total) / (f64::from(members) * RESAMPLE_DIVISOR);
    (predicted, mean)
}

/// Bound on `|bagged mean - reference mean|` for `members` nonnegative
/// predictions, every value the running-mean recurrence forms being at most
/// `largest` and the reference one rounded quotient of an exact sum.
///
/// Each step of `m += (v - m) / k` rounds three times (difference, quotient,
/// sum) and adds at most `(2 + u/2) u L` for `k >= 2`, the first step being
/// exact, so the mean errs by at most `(M - 1)(2 + u/2) u L`; the reference
/// adds `u L`. With `u = EPSILON / 2` the total is at most `2 M u L`, which
/// is `M * EPSILON * L` (chapter section "Rounding of the mean").
fn mean_error_bound(members: u32, largest: f64) -> f64 {
    f64::from(members) * f64::EPSILON * largest
}

fn main() {
    assert_eq!(SplitMix64::VERSION.get(), 1, "replay boundary");

    // `fill_into` writes the same indices as repeated `at` addresses.
    let design = Bootstrap::<SplitMix64>::new(DATA.len(), RESAMPLE_SIZE).expect("positive sizes");
    let mut resample = [0_usize; RESAMPLE_SIZE];
    design
        .fill_into(SEED, 0, &mut resample)
        .expect("buffer length equals the resample size");
    for (draw, &index) in (0_u64..).zip(&resample) {
        assert_eq!(index, design.at(SEED, 0, draw));
    }

    // Two members: Welford's mean `p0 + (p1 - p0) / 2` is exact for these
    // dyadic predictions, so it equals the independent mean bit for bit.
    let (predicted, mean) = bag(2);
    assert_eq!(predicted.to_bits(), mean.to_bits());
    println!("2 members: {predicted}");

    // Eight members: the running mean divides by 3, 5, 6 and 7, and the
    // distance from the independent mean obeys the chapter's derived bound.
    let largest = f64::from(*DATA.iter().max().expect("non-empty"));
    let (predicted, mean) = bag(8);
    assert!((predicted - mean).abs() <= mean_error_bound(8, largest));
    println!("8 members: {predicted}");
}
