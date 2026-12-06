# Online Moments

<!-- generated-figure-start -->
![Figure 3.1 — Online Moments](figures/ch03/fig01_3_online_moments.svg)
*Figure 3.1 — Online Moments*
<!-- generated-figure-end -->

Tyche's ordered statistics are online accumulators with explicit denominator
policies, so a study never buffers a response history in order to summarize
it. `Moments<T>` tracks a scalar observation stream with the Welford-Chan
recurrence: a running mean and a centered sum of squares that are stable
against cancellation and mergeable across partitions.

## The accumulator

`Moments::new()` starts empty and `update(value)` folds one observation in.
`count()` reports how many observations have arrived, and `is_empty()`
distinguishes a fresh accumulator from one that has seen data.

After any update the running `mean()` and `centered_sum()` are immediately
available, and `variance::<Policy>()` selects the denominator at the type
level.

> **Contract** — `mean()` returns `InsufficientSamples` until at least one
> observation arrives, and each variance policy carries its own
> `MINIMUM_SAMPLES`. `InsufficientSamples` reports both the `required` and
> `actual` counts, so a study can surface exactly how many responses were
> missing.

`PopulationVariance` divides by `n` (minimum one sample) and `SampleVariance`
divides by `n - 1` (minimum two). `VariancePolicy<T>` is the public seam, so
a study can define its own denominator convention without reimplementing a
variance.

## Merging partitions

`merge(other)` combines two accumulators with Chan's recurrence. A Moirai
study that partitions a response stream across workers can reduce per-worker
`Moments` at the boundary and merge them into the same mathematical moments as the
concatenated stream (floating-point rounding depends on partition order) — no re-reading of history.

## Interpretation

For a deterministic Sobol or Latin-hypercube sweep, `Moments` summarizes a
response's location and spread. The same accumulator over the `f(A)` values
of a Saltelli design provides the variance estimate that the sensitivity
estimators normalize against.

The following is a focused, non-standalone API fragment:

```rust,ignore
use tyche_core::statistics::{Moments, PopulationVariance, SampleVariance};

let mut moments = Moments::new();
moments.update(1.0);
moments.update(2.0);
moments.update(3.0);
assert_eq!(moments.mean()?, 2.0);
assert_eq!(moments.variance::<PopulationVariance>()?, 2.0 / 3.0);
assert_eq!(moments.variance::<SampleVariance>()?, 1.0);
```

## Checked multivariate covariance

`Covariance<T, N>` accumulates fixed-width paired observations and returns a
symmetric centered-product matrix and mean vector. For partitions with counts
n_a and n_b and mean difference d, the combined matrix is
`S_a + S_b + (n_a n_b / (n_a + n_b)) d d^T`. The population/sample
policies divide by n or n-1; signed Pearson is C_ij / sqrt(C_ii C_jj),
with exponent scaling to avoid overflowing intermediate products.
Constant-coordinate correlation is undefined, not zero. Nonfinite input,
count overflow and unrepresentable arithmetic fail transactionally. The
fixed-width state and scratch use O(N²) storage and no heap allocations per
observation. To reduce cancellation in the mean difference, the accumulator
stores the first observation as an origin and the running mean as an offset
from that origin. Merging translates the right group into the left origin;
the public mean adds the offset back. For fixed dimension N this costs N
additional scalars relative to an absolute-mean accumulator. The [NIST StRD
NumAcc1](https://www.itl.nist.gov/div898/strd/univ/addinfo/numacc1.html) exact
mean (10,000,002) and sample variance (1) are checked in both precisions,
including permutations and partition merging. Floating-point rounding,
origin-difference overflow and centered-sum range remain limitations; the
API does not claim exact or arbitrary-range arithmetic.
Covariance entries carry the product of the units of their coordinates;
callers must retain those dimensions. The executable example
`cargo run -p tyche-core --example covariance_reference` checks an independent
integer matrix, including signed cross-covariance.

### Integer frequency weights

`Covariance::update_frequency(observation, NonZeroU64)` treats the weight as
literal repetition of the same finite observation. The count is the sum of
frequencies; population and sample denominators are W and W-1. The positive
integer type rules out zero or fractional frequencies. Reliability weights
and importance weights have different estimands and are not accepted by this
API. A compressed group has zero within-group centered products and enters
the same Chan recurrence as a partition; its cost is independent of its
multiplicity. No additional state or heap allocation is needed. Floating-point
rounding can differ from explicitly expanded observations.

Three copies of (1,5) and one of (5,-3) have mean (2,3), population covariance
[[3,-6],[-6,12]] and sample covariance [[4,-8],[-8,16]]. Run
`cargo run --locked -p tyche-core --release --example frequency_reference`
for the exact oracle and descriptive compressed-versus-expanded timings.

## Borrowed robust order statistics

`SortedSample` validates a finite nondecreasing slice once and then borrows
it without allocating or mutating it. Min/max, conventional sample median
and empirical inverse-CDF quantiles are O(1) per query after O(n) validation.
`EmpiricalProbability` expresses p exactly as a rational in [0,1].
The type-1 rank is max(1, ceil(n p)), with p=0 selecting the first value.
Integer multiplication uses u128, so rank selection never rounds a scalar
probability across an integer boundary. The even-sample median is the
midpoint of the central pair, deliberately distinct from the type-1
half-quantile. Empirical IQR is Q(3/4) minus Q(1/4), with no interpolation.
Midpoints avoid overflowing the sum of large same-sign values; results
retain native floating-point rounding. Nonfinite/empty/decreasing input
and unrepresentable IQR fail explicitly. Callers own sorting and scratch;
MAD and other quantile methods are not yet supplied. The conformal
finite-sample corrected rank is a distinct policy, not this estimator.

Run `cargo run --locked --release -p tyche-core --example order_reference`
for the exact rational witness and reusable-view timing.
