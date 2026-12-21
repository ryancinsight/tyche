# Bootstrap confidence intervals

`uncertainty::BootstrapIntervalPolicy` turns finite, sorted bootstrap
replicate statistics into an equal-tail interval using Tyche's exact
rational empirical inverse-CDF rank (type 1). Tyche owns the rank
convention; the caller chooses the estimand and a resampling design that
fits the data. A nominal 95% interval uses a tail probability of 1/40.

For tail probability p and original statistic t, the percentile interval is
[Q(p), Q(1-p)] and the basic interval is [2t-Q(1-p), 2t-Q(p)]. The two
differ for skewed or discrete samples. Both are approximate confidence
intervals, not conformal prediction intervals, and neither guarantees
finite-sample coverage. A constant replicate distribution gives a point
percentile interval; that is not evidence of certainty.

Example: enumerate the four ordered size-two samples from {0,2}. Their sorted
means are [0,1,1,2]. With p=1/4 the type-1 ranks are 1 and 3, so the
percentile interval is [0,1] and the basic interval around the original
mean 1 is [1,2]. This small discrete fixture tests ranks and reflection,
not coverage.

The policy validates the borrowed sorted slice in O(n) and never sorts or
allocates. Each basic endpoint is correctly rounded: when 2t is finite the
doubling is exact and one subtraction rounds; when 2t overflows the
endpoint is computed as 2(t - Q/2), where halving Q only drops bits far
below the result's last place, so it still rounds once and a finite
endpoint is never rejected. For spacing u above one, t=1-3u and Q=-2-4u
give exactly 4-2u, where the nested form t+(t-Q) returns 4-4u. Randomized
bit-exact tests pin the overflow path, in binary64 and binary32, against
single-rounding oracles. Nonfinite or
unrepresentable endpoints return typed errors.

Run `cargo run --locked -p tyche-core --example resampling_reference`.

## Evaluating replicate statistics

`Bootstrap::evaluate_into` evaluates a caller-supplied statistic over
borrowed observation rows and reusable index scratch. A complete row is
the resampling unit, so paired or multivariate observations are sampled
together. Disjoint replicate ranges reproduce the same counter addresses
whatever the scheduling, and a failure keeps only the successful output
prefix. This covers paired IID row resampling, not temporal or stratified
designs.

Exact finite-sample coverage counterexample: for two IID Bernoulli
observations with true success probability 1/4 and nominal 50% intervals,
enumerate all sixteen equally likely ordered latent outcomes. Only the six
mixed samples cover the truth under the percentile rule; none do under the
basic rule. At true probability 3/4 the roles reverse. This is a property
of the discrete type-1 convention, not simulation error. The regression
runs on all four supported scalar types with exact dyadic arithmetic.

## Ordered observations: moving blocks

`sampling::MovingBlockBootstrap` selects contiguous length-L blocks with
replacement from the N-L+1 possible starts, without wrapping, and emits
exactly block_count × L indices into caller storage. The caller chooses the
length and count for an approximately stationary, weakly dependent series;
the design does not select a block length or guarantee coverage.

For N=5, L=2, three blocks, seed 17 and replicate zero, independent integer
counter arithmetic gives starts [0,2,2], hence [0,1,2,3,2,3]. Block starts
reuse the ordinary bootstrap's counter addresses, so length one replays the
IID design exactly. Record the design kind, N, L, count and stream version,
and do not assume two designs on the same seed are independent. A fill
takes one bounded draw per block and O(count × L) writes, with no scratch
or allocation.

## Grouped observations: stratified bootstrap

`StratifiedBootstrap` borrows positive contiguous stratum sizes and draws
each stratum's original count with replacement from that stratum, so whole
rows are resampled and stratum counts are preserved. The caller groups the
rows and establishes exchangeability within each stratum; this is not a
survey-weighted or cluster bootstrap. Draw addresses are global output
ordinals, so separate strata never reuse a logical draw address, and a
single stratum replays the ordinary IID design exactly. For sizes [2,3,1],
seed 17 and replicate zero, the independent integer oracle gives
[0,1,3,2,2,5]. Validation is O(strata) and a fill is O(rows), with no
allocation. Record stratum order and sizes, the seed and the stream version.

## Bias-corrected and accelerated (BCa) intervals

`BootstrapIntervalPolicy::bca` takes sorted replicate statistics, the
original estimate and one leave-one-out jackknife estimate per observation,
in any supported scalar type. The bias probability is (replicates below +
half of those tied) / B, and z0 is its normal quantile. The acceleration is
a = -g / (6 sqrt(n)) for the population skewness g of the n jackknife
values. Each nominal normal quantile z maps to
Phi(z0 + (z0 + z) / (1 - a (z0 + z))), and the endpoints are type-1 ranks
of those binary64 probabilities, computed exactly from their bits. When z0
and a are both exactly zero the policy's rational ranks are kept, so the
interval equals the percentile interval (for ten replicates and tails 1/10
and 9/10, ranks 1 and 9, where rounded binary64 ranks would give 2 and 10).
Degenerate bias, a jackknife whose skewness is undefined (constant
values), a crossed pole, a saturated
probability and reversed endpoints are refused with typed errors rather
than clipped.

The normal quantile is Wichura's AS 241, with one Halley step against the
same CDF in the tails; against a 200-bit reference it is within four ulps
over the whole open unit interval, down to the smallest subnormal. It
replaces a bisection of up to 80 `erfc` calls with one logarithm, one
`erfc` and one exponential.

Independent reference: for the 256 ordered means of [1,2,4,8], SciPy 1.17
`ndtri`/`ndtr` give z0 = 0.0784124127331122, a = 0.054733977874974894 and
adjusted probabilities [0.05181969691729895, 0.9911722849290548]. The
type-1 ranks 14 and 254 and the interval [1.75, 7] are computed separately
(SciPy's own bootstrap interpolates), and hold in binary64, binary32 and
both Eunomia wrappers.

Exhaustive Bernoulli check: all 16 ordered four-observation samples with
all 256 ordered resamples each, nominal 75%. At p = 1/4 the exact
coverage, refusal and miss probabilities are 162/256, 82/256 and 12/256; at
p = 1/2 they are 14/16, 2/16 and 0/16. Refusals (constant samples) are not
counted as intervals. These are exact enumerations of one small discrete
case, not a general coverage claim.

## IID standard error of the mean

`CheckedMoments::iid_mean_standard_error` returns
sqrt(M2 / ((n-1) n)), the sample standard deviation over √n. The product
(n-1) n is formed exactly in 128-bit integers, so the stored centered sum
goes through one division and one square root, with the same subnormal
guard as the standard deviation. If the product exceeds the scalar's
range (binary32 within about 2^38 of the largest u64 count) both are rescaled by exact
powers of two. It assumes independent observations; it
is not a confidence bound or an estimator for correlated data.
