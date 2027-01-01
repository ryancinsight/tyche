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
    gum::<3>(criterion);
    gum::<8>(criterion);
    gum::<16>(criterion);
    group::<3>(criterion);
    group::<8>(criterion);
    group::<16>(criterion);
}

criterion_group!(benches, propagation);
criterion_main!(benches);

// Compare on identical unit-standardized data. Keep IDs runtime-visible.
// The coverage benchmark includes quantile inversion, the interval one
// reuses a fixed budget and probability at a new center.
fn gum<const N: usize>(criterion: &mut Criterion) {
    use tyche_core::uncertainty::gum::{
        Degrees, Dependence, Evaluation, FactorCache, Prepared, Source, propagate,
    };
    let ids: [String; N] = core::array::from_fn(|i| format!("source-{i}"));
    let sources = ids.each_ref().map(|id| Source {
        id: id.as_str(),
        standard: 1.0_f64,
        degrees: Degrees::Finite(31.),
        evaluation: Evaluation::TypeA,
    });
    let j = [core::array::from_fn(|i| if i % 2 == 0 { 1. } else { -0.5 })];
    let r = core::array::from_fn(|i| core::array::from_fn(|k| if i == k { 1. } else { 0.25 }));
    let mut group = criterion.benchmark_group("gum");
    group.bench_function(BenchmarkId::new("covariance", N), |b| {
        b.iter(|| propagate_covariance(black_box(&j), black_box(&r)));
    });
    group.bench_function(BenchmarkId::new("paired", N), |b| {
        b.iter(|| {
            propagate(
                black_box(&sources),
                black_box(&j),
                Dependence::JointSample {
                    observations: 32,
                    correlation: black_box(&r),
                },
            )
        });
    });
    group.bench_function(BenchmarkId::new("independent", N), |b| {
        b.iter(|| propagate(black_box(&sources), black_box(&j), Dependence::Independent));
    });
    let paired = Prepared::new(
        &sources,
        Dependence::JointSample {
            observations: 32,
            correlation: &r,
        },
    )
    .expect("paired model");
    let independent = Prepared::new(&sources, Dependence::Independent).expect("independent model");
    assert_eq!(
        paired.propagate(&j).expect("valid").covariance,
        propagate_covariance(&j, &r).expect("baseline")
    );
    group.bench_function(BenchmarkId::new("prepared_paired", N), |b| {
        b.iter(|| black_box(&paired).propagate(black_box(&j)));
    });
    group.bench_function(BenchmarkId::new("prepared_independent", N), |b| {
        b.iter(|| black_box(&independent).propagate(black_box(&j)));
    });
    group.bench_function(BenchmarkId::new("signed_budget", N), |b| {
        b.iter(|| black_box(&paired).budget(black_box(&j[0])));
    });
    group.bench_function(BenchmarkId::new("signed_shares", N), |b| {
        b.iter(|| black_box(&paired).shares(black_box(&j[0])));
    });
    group.bench_function(BenchmarkId::new("independent_budget", N), |b| {
        b.iter(|| black_box(&independent).budget(black_box(&j[0])));
    });
    group.bench_function(BenchmarkId::new("independent_shares", N), |b| {
        b.iter(|| black_box(&independent).shares(black_box(&j[0])));
    });
    gum_rows(&mut group, &paired, &j[0]);
    if N == 3 {
        let [output] = propagate(&sources, &j, Dependence::Independent)
            .expect("model")
            .outputs;
        group.bench_function("student", |b| {
            b.iter(|| black_box(output).coverage(black_box(0.95)));
        });
        let mut cache = FactorCache::default();
        let c = output.coverage_cached(0.95, &mut cache).expect("coverage");
        group.bench_function("cached_student", |b| {
            b.iter(|| black_box(output).coverage_cached(black_box(0.95), black_box(&mut cache)));
        });
        let mut factors: [FactorCache; 2] = Default::default();
        group.bench_function("alternating_one", |b| {
            b.iter(|| {
                [0.95, 0.99].map(|q| {
                    black_box(&output).coverage_cached(black_box(q), black_box(&mut cache))
                })
            });
        });
        group.bench_function("alternating_two", |b| {
            b.iter(|| {
                [0.95, 0.99].map(|q| {
                    black_box(&output).coverage_cached_in(black_box(q), black_box(&mut factors))
                })
            });
        });
        group.bench_function("reuse", |b| {
            b.iter(|| black_box(c).interval(black_box(100.)));
        });
    }
    group.finish();
}

fn gum_rows<const N: usize>(
    group: &mut criterion::BenchmarkGroup<'_, criterion::measurement::WallTime>,
    paired: &tyche_core::uncertainty::gum::Prepared<'_, '_, f64, N>,
    row: &[f64; N],
) {
    let sparse = core::array::from_fn(|i| if i % 4 == 0 { row[i] } else { 0. });
    group.bench_function(BenchmarkId::new("sparse_budget", N), |b| {
        b.iter(|| black_box(paired).budget(black_box(&sparse)));
    });
    let rows: [[f64; N]; 32] = core::array::from_fn(|i| core::array::from_fn(|k| row[(i + k) % N]));
    group.bench_function(BenchmarkId::new("joint_32", N), |b| {
        b.iter(|| {
            black_box(paired)
                .propagate(black_box(&rows))
                .expect("valid")
                .outputs
                .iter()
                .map(tyche_core::uncertainty::gum::Combined::standard)
                .sum::<f64>()
        });
    });
    group.bench_function(BenchmarkId::new("marginals_32", N), |b| {
        b.iter(|| {
            black_box(paired)
                .marginals(black_box(&rows))
                .map(|u| u.expect("valid").standard())
                .sum::<f64>()
        });
    });
}
