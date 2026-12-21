//! First-order propagation cost instrument.
//!
//! Times `propagate_covariance` (validation included) and
//! `propagate_factor_covariance` for 3, 8 and 16 inputs and as many outputs,
//! against plain sequential sums on the same data: `naive_dense` is the
//! `O(n⁴)` per-entry double sum and `naive_two_stage` the usual `O(n³)`
//! `J (C Jᵀ)`, so the price of correct rounding and validation is visible.
//! `dense_uncorrelated` times a diagonal covariance with one input per
//! output, whose off-diagonal entries are exact zeros, and
//! `dense_two_block` two independent blocks of inputs with dense rows.

use core::hint::black_box;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use tyche_core::uncertainty::{propagate_covariance, propagate_factor_covariance};

type Square<const N: usize> = [[f64; N]; N];

#[expect(clippy::cast_precision_loss, reason = "small indices")]
fn inputs<const N: usize>() -> (Square<N>, Square<N>, Square<N>) {
    // A well-conditioned SPD covariance L Lᵀ with a lower-triangular L.
    let factor: [[f64; N]; N] = core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            if column <= row {
                1.0 / (1.0 + (row + column) as f64)
            } else {
                0.0
            }
        })
    });
    let covariance: [[f64; N]; N] = core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            (0..N)
                .map(|source| factor[row][source] * factor[column][source])
                .sum()
        })
    });
    let jacobian: [[f64; N]; N] = core::array::from_fn(|row| {
        core::array::from_fn(|column| ((row * 7 + column * 3) % 11) as f64 - 5.0)
    });
    // Exact symmetry for validation.
    let symmetric: Square<N> = core::array::from_fn(|row| {
        core::array::from_fn(|column| covariance[row.max(column)][row.min(column)])
    });
    (jacobian, symmetric, factor)
}

fn naive<const N: usize>(jacobian: &[[f64; N]; N], covariance: &[[f64; N]; N]) -> [[f64; N]; N] {
    core::array::from_fn(|a| {
        core::array::from_fn(|b| {
            (0..N)
                .map(|k| {
                    jacobian[a][k]
                        * (0..N)
                            .map(|l| covariance[k][l] * jacobian[b][l])
                            .sum::<f64>()
                })
                .sum()
        })
    })
}

fn naive_two_stage<const N: usize>(
    jacobian: &[[f64; N]; N],
    covariance: &[[f64; N]; N],
) -> [[f64; N]; N] {
    // T = C Jᵀ, then J T: n³ multiply-adds each.
    let projected: [[f64; N]; N] = core::array::from_fn(|k| {
        core::array::from_fn(|b| (0..N).map(|l| covariance[k][l] * jacobian[b][l]).sum())
    });
    core::array::from_fn(|a| {
        core::array::from_fn(|b| (0..N).map(|k| jacobian[a][k] * projected[k][b]).sum())
    })
}

fn group<const N: usize>(criterion: &mut Criterion) {
    let (jacobian, covariance, factor) = inputs::<N>();
    let mut group = criterion.benchmark_group("propagation");
    group.bench_with_input(BenchmarkId::new("naive_dense", N), &N, |bencher, _| {
        bencher.iter(|| naive(black_box(&jacobian), black_box(&covariance)));
    });
    group.bench_with_input(BenchmarkId::new("naive_two_stage", N), &N, |bencher, _| {
        bencher.iter(|| naive_two_stage(black_box(&jacobian), black_box(&covariance)));
    });
    group.bench_with_input(BenchmarkId::new("dense_validated", N), &N, |bencher, _| {
        bencher.iter(|| propagate_covariance(black_box(&jacobian), black_box(&covariance)));
    });
    // Uncorrelated: diagonal covariance and one input per output, so every
    // off-diagonal entry is an exact zero.
    let diagonal: Square<N> = core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            if row == column {
                covariance[row][row]
            } else {
                0.0
            }
        })
    });
    let identity: Square<N> = core::array::from_fn(|row| {
        core::array::from_fn(|column| f64::from(u8::from(row == column)))
    });
    group.bench_with_input(
        BenchmarkId::new("dense_uncorrelated", N),
        &N,
        |bencher, _| {
            bencher.iter(|| propagate_covariance(black_box(&identity), black_box(&diagonal)));
        },
    );
    // Two independent blocks of inputs, each output reading every input of
    // one block: half the entries are structural zeros with dense rows.
    let blocks: Square<N> = core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            if (row < N / 2) == (column < N / 2) {
                covariance[row][column]
            } else {
                0.0
            }
        })
    });
    let block_rows: Square<N> = core::array::from_fn(|row| {
        core::array::from_fn(|column| {
            if (row < N / 2) == (column < N / 2) {
                jacobian[row][column]
            } else {
                0.0
            }
        })
    });
    group.bench_with_input(BenchmarkId::new("dense_two_block", N), &N, |bencher, _| {
        bencher.iter(|| propagate_covariance(black_box(&block_rows), black_box(&blocks)));
    });
    group.bench_with_input(BenchmarkId::new("factor", N), &N, |bencher, _| {
        bencher.iter(|| propagate_factor_covariance(black_box(&jacobian), black_box(&factor)));
    });
    group.finish();
}

fn propagation(criterion: &mut Criterion) {
    group::<3>(criterion);
    group::<8>(criterion);
    group::<16>(criterion);
}

criterion_group!(benches, propagation);
criterion_main!(benches);
