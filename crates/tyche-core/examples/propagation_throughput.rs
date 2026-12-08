//! Descriptive comparison with dense and matched unchecked factor contractions.

use std::{hint::black_box, time::Instant};
use tyche_core::uncertainty::propagate_factor_covariance;

fn dense(j: &[[f64; 2]; 2], c: &[[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let mut output = [[0.0; 2]; 2];
    for (left, row) in j.iter().zip(&mut output) {
        for (right, entry) in j.iter().zip(row) {
            for (&a, covariance_row) in left.iter().zip(c) {
                for (&b, &value) in right.iter().zip(covariance_row) {
                    *entry += a * value * b;
                }
            }
        }
    }
    output
}

// Benchmark-only same-representation baseline. Not a public numerical API.
fn unchecked_factor(j: &[[f64; 2]; 2], l: &[[f64; 6]; 2]) -> [[f64; 2]; 2] {
    let mut projected = [[0.0; 6]; 2];
    for (gradient, row) in j.iter().zip(&mut projected) {
        for (&derivative, factor_row) in gradient.iter().zip(l) {
            for (sum, &entry) in row.iter_mut().zip(factor_row) {
                *sum += derivative * entry;
            }
        }
    }

    let mut covariance = [[0.0; 2]; 2];
    for (row, left) in projected.iter().enumerate() {
        for (col, right) in projected.iter().take(row + 1).enumerate() {
            let mut value = 0.0;
            for (&a, &b) in left.iter().zip(right) {
                value += a * b;
            }
            covariance[row][col] = value;
            covariance[col][row] = value;
        }
    }
    covariance
}

const QUERIES: usize = 131_072;

fn time(mut evaluate: impl FnMut() -> [[f64; 2]; 2]) -> u128 {
    let start = Instant::now();
    for _ in 0..QUERIES {
        black_box(evaluate());
    }
    start.elapsed().as_nanos()
}

fn main() {
    let j = [[1.0_f64, 2.0], [3.0, -1.0]];
    let c = [[4.0_f64, 1.0], [1.0, 9.0]];
    let l = [
        [1.0_f64, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ];
    let reference = dense(&j, &c);
    let result = propagate_factor_covariance(&j, &l).expect("finite fixture");
    assert_eq!(
        reference.map(|row| row.map(f64::to_bits)),
        result.map(|row| row.map(f64::to_bits))
    );

    assert_eq!(
        reference.map(|row| row.map(f64::to_bits)),
        unchecked_factor(&j, &l).map(|row| row.map(f64::to_bits))
    );
    assert_eq!(reference, [[44.0, -1.0], [-1.0, 39.0]]);

    let dense_time = || time(|| dense(black_box(&j), black_box(&c)));
    let unchecked_time = || time(|| unchecked_factor(black_box(&j), black_box(&l)));
    let factor_time = || {
        time(|| propagate_factor_covariance(black_box(&j), black_box(&l)).expect("finite fixture"))
    };
    let mut samples = [[0_u128; 9]; 3];
    // Rotate starting position equally across nine batches.
    for batch in 0..9 {
        for offset in 0..3 {
            let lane = (batch + offset) % 3;
            samples[lane][batch] = match lane {
                0 => dense_time(),
                1 => unchecked_time(),
                _ => factor_time(),
            };
        }
    }
    println!("raw dense ns: {:?}", samples[0]);
    println!("raw unchecked factor ns: {:?}", samples[1]);
    println!("raw checked factor ns: {:?}", samples[2]);
    for lane in &mut samples {
        lane.sort_unstable();
    }
    println!(
        "{QUERIES} queries/batch: dense median {} ns; unchecked factor median {} ns; checked factor median {} ns",
        samples[0][4], samples[1][4], samples[2][4]
    );
    println!(
        "factor {} B, dense input {} B, output {} B, projected factor {} B",
        size_of_val(&l),
        size_of_val(&c),
        size_of_val(&result),
        size_of::<[[f64; 6]; 2]>()
    );
}
