//! Descriptive comparison with a small independent dense contraction.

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

    let mut dense_samples = [0_u128; 9];
    let mut factor_samples = [0_u128; 9];
    let dense_time = || time(|| dense(black_box(&j), black_box(&c)));
    let factor_time = || {
        time(|| propagate_factor_covariance(black_box(&j), black_box(&l)).expect("finite fixture"))
    };
    for (index, (dense_ns, factor_ns)) in dense_samples
        .iter_mut()
        .zip(&mut factor_samples)
        .enumerate()
    {
        if index.is_multiple_of(2) {
            *dense_ns = dense_time();
            *factor_ns = factor_time();
        } else {
            *factor_ns = factor_time();
            *dense_ns = dense_time();
        }
    }
    println!("raw dense ns: {dense_samples:?}");
    println!("raw checked factor ns: {factor_samples:?}");
    dense_samples.sort_unstable();
    factor_samples.sort_unstable();
    println!(
        "{QUERIES} queries/batch: dense median {} ns; factor median {} ns",
        dense_samples[4], factor_samples[4]
    );
    println!(
        "factor {} B, dense input {} B, output {} B, projected factor {} B",
        size_of_val(&l),
        size_of_val(&c),
        size_of_val(&result),
        size_of::<[[f64; 6]; 2]>()
    );
}
