# Bootstrap confidence intervals

The equal-tail policy consumes finite, sorted bootstrap replicate statistics
using the existing exact rational empirical inverse-CDF rank (type 1).
Tyche owns the rank convention; the consumer chooses the estimand and valid
resampling design. A nominal 95% interval uses a tail probability of 1/40.

For tail probability p and original statistic t, the percentile interval
is [Q(p), Q(1-p)] and the basic interval is
[2t-Q(1-p), 2t-Q(p)]. The methods are not equivalent in skewed or discrete
samples. Both are approximate confidence intervals, not conformal
prediction intervals or guaranteed finite-sample coverage. A constant
replicate distribution is reported as a point percentile interval, not
interpreted as certainty. BCa, studentization, and broader coverage
qualification are still separate work.

Example: enumerate the four ordered size-two samples from {0,2}.
Their sorted means are [0,1,1,2]. With p=1/4, type-1 ranks are 1 and 3:
percentile [0,1], basic [1,2] around the original mean 1. This deliberately
small discrete fixture tests rank and reflection, not coverage.

The API validates the borrowed sorted slice, never sorts or allocates.
The basic reflection uses exact finite doubling followed by one rounded
subtraction. If doubling overflows, it falls back to t + (t - Q) to recover
representable endpoints without promising a single rounding in that regime.
Nonfinite or unrepresentable endpoints return typed errors. For spacing u
above one, t=1-3u and Q=-2-4u give exactly 4-2u, whereas the previous nested
subtraction returns 4-4u. No new state, allocation or replay law is introduced.

Run cargo run --locked -p tyche-core --example resampling_reference.

`Bootstrap::evaluate_into` evaluates caller-selected statistics over borrowed observation rows and reusable index scratch. Paired rows are sampled together; no separate component draws. Output partitions preserve replicate addresses, and errors retain only the successful output prefix. This qualifies paired IID row resampling, not arbitrary temporal or stratified designs.

Exact finite-sample coverage counterexample: for two IID Bernoulli observations, the true success probability 1/4 and nominal 50% intervals, enumerate all sixteen equally likely ordered latent outcomes (one successful category among four). Only the mixed samples (six outcomes) cover the truth under the percentile rule; none cover it under the basic rule. At true probability 3/4 the roles reverse. This is a property of the declared discrete type-1 interval convention, not a random simulation error or a general coverage guarantee. The regression uses all four supported scalar types and exact dyadic arithmetic.

## Ordered observations: moving blocks

`sampling::MovingBlockBootstrap` selects contiguous length-L blocks with
replacement from N-L+1 possible starts, without circular wrapping. It emits
exactly block_count times L indices into caller storage. The consumer must
choose an appropriate length and count for its approximately stationary,
weakly dependent series. It does not guarantee coverage.

For N=5, L=2, three blocks, seed 17 and replicate zero, independent integer
counter arithmetic gives starts [0,2,2], hence [0,1,2,3,2,3]. Length one
replays the ordinary IID design. Block selection shares its counter domain;
retain design kind, N, L, count and stream version in replay records, and
do not assume independence between designs using the same seed.
The fill requires one bounded draw per block, O(count * L) writes, constant
design state and no internal scratch. Native allocation qualification is
required; throughput measurements remain open.

## Grouped observations: stratified bootstrap

`sampling::StratifiedBootstrap` borrows positive contiguous stratum sizes
and emits the original count from each stratum, with replacement. It
resamples complete rows. The caller groups observations and establishes
exchangeability within each stratum; this is not a survey-weighted or
cluster bootstrap. It uses the existing bounded-index kernel and global
draw ordinals, so separate strata do not reuse the same logical draw
addresses. A single stratum exactly replays ordinary IID bootstrap.
For sizes [2,3,1], seed 17 and replicate zero, the independent integer
oracle gives [0,1,3,2,2,5]. State is a borrowed slice and total size;
validation is O(strata), fill is O(total rows), no internal allocation.
Record stratum order, sizes, seed and stream version; neither guaranteed
coverage nor independence of distinct designs with identical seeds is claimed.

The release-mode `stratified_throughput` example compares identical indices
with explicit grouped `Bootstrap::at` calls, preallocates output outside the
timed loops, and prints native state sizes and nine elapsed-time samples.
Hosted timings are descriptive, not isolated-core confidence intervals.

## Bias-corrected and accelerated interval (binary64)

BCa takes sorted bootstrap statistics, the original estimate and leave-one-out jackknife estimates. The bias probability is (number below + half the number tied)/B. With population skewness g of the jackknife values, acceleration a = -g/(6 sqrt(n)); z0 is the standard-normal inverse CDF of the bias probability. Each nominal z is adjusted through Phi(z0 + (z0+z)/(1-a(z0+z))). Tyche reuses Eunomia erfc, shared sample shape, and exact type-1 rank selection of the rounded binary64 probability. It refuses degenerate bias, constant jackknife, pole crossings and saturated tail probabilities; no arbitrary clipping or guaranteed coverage. This first slice is f64 only. Independent SciPy 1.17 oracle enumerates 256 ordered means of [1,2,4,8], giving z0=0.0784124127331122, a=0.054733977874974894, adjusted probabilities [0.05181969691729895,0.9911722849290548], ranks 14/254 and interval [1.75,7].

When bias correction and acceleration are both exactly zero, use the original rational percentile ranks. This preserves the identity at discontinuous empirical ranks (for ten replicates and tails 1/10 and 9/10, ranks 1 and 9, not the rounded binary64 ranks 2 and 10). Nonzero adjustments still use the rounded binary64 adjusted probabilities. Saturated endpoints remain rejected.

### Finite-sample coverage and inversion qualification

Exhaustive Bernoulli BCa candidate: all 16 ordered four-observation samples and 256 ordered resamples each, nominal 75% interval. Independent binomial counts and normal adjustment give nonconstant endpoint pairs [0,1/2], [1/4,3/4], [1/2,1]. At p=1/4 the exact unconditional coverage/refusal/miss probabilities are 162/256, 82/256, 12/256; at p=1/2 they are 14/16, 2/16, 0/16. Refusals are not counted as intervals. Native zero-allocation, strict-less-than tie mutation and restored test pending. Normal-tail inversion now stops when the rounded midpoint equals a bound (remaining fixed iterations cannot change the final midpoint). Bitwise predecessor comparison over exponent/mantissa fixtures and nine-sample native throughput comparison against `bd52a98` are required. No speedup or general coverage claim before evidence.

The coverage denominator includes all original samples; conditional coverage among returned intervals is 162/174 or 14/14 respectively. These are exact discrete enumeration results, not Monte Carlo confidence limits or a general claim of nominal coverage. Run `cargo test --locked -p tyche-core --test main bca_reference::exhaustive_bernoulli_bca_coverage_and_refusals` and `cargo run --release --locked -p tyche-core --example bca_throughput`. The benchmark compares identical inputs and output bits against the fixed-iteration predecessor; hosted timings are descriptive only.
