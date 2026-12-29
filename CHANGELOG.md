# Changelog

## Unreleased

- Move the Git facade's Consus dependencies to Consus main (`cc32b75`):
  Compression 0.6.2, Core 0.5.2 and Zarr 0.8.0, so Atlas can pin Tyche
  beside Metis and Gaia at their current tips. No API change.

## tyche-core 0.8.4

- Compute symmetric variance terms once and skip inactive shares.
- Stream individual uncertainties with `Prepared::marginals`. Use
  `coverage_cached_in` with a fixed-size array for alternating factors.
  The existing single-entry cache and full covariance APIs remain available.

## tyche-core 0.8.3

- Add named uncertainty budgets, effective degrees of freedom and marginal
  coverage under explicit dependence assumptions (#289). Reuse validation
  and quantiles with `Prepared` and `FactorCache`. The optional `aequitas`
  feature checks mixed-input derivatives and output dimensions.

## tyche-core 0.8.2

- Add typed motion, noise, elapsed-time and covariance roles for
  `ConstantVelocityKalman` behind the optional `aequitas` feature, reusing
  the factorized Joseph correction and validating sigma conversion,
  covariance and inputs before an update commits. The scalar path stays
  for users without units (#285, #290).

## tyche-core 0.8.1

- `distribution::kernel` takes its two-sum and two-product from Eunomia's
  public error-free transformations (`eunomia::eft`) instead of private
  copies. An overflowed sum or product still carries a zero low word, so
  infinities stay infinite; results are unchanged (#280, #286).

## tyche-core 0.8.0

- Move to Eunomia 0.14.1 (`default-features = false`; Eunomia 0.14 gates
  its foreign `bytemuck` implementations behind a feature and removes
  `FloatElement::default_epsilon`), `hermes-simd` 0.13.0 for the optional
  `hermes` feature, and Aequitas 0.14.4 in the qualification workflows.
  A normal dependency moving to a new pre-1.0 line makes this a minor
  release; no Tyche API changed, and `tyche-core`'s runtime graph is
  Eunomia alone (#283, #284).

## tyche-core 0.7.18

- Move to Eunomia 0.13.18, which makes its error-free transformations and
  `DoubleWord` public (eunomia #346) (#281, #282).

## tyche-core 0.7.17

- Add the no_std, stack-allocated `ConstantVelocityKalman<T, D>`, with one
  validated Joseph-form covariance correction shared across synchronous
  tracks (#278, #279).

## tyche-core 0.7.16

- Enable `hermes` to use `HermesSampler` for allocation-free normal,
  paired normal and exponential fills through the crates.io release of
  Hermes 0.12.1. The Git facade forwards the same feature and type.
  Both paths use Core's existing counter domains. Default dependencies,
  scalar streams and Ziggurat selection remain unchanged.

## tyche-core 0.7.15

- Add allocation-free sample streams with checked ranges, including the
  original Box–Muller scalar and pair sequences. Select Ziggurat explicitly
  for faster Normal and Exponential draws. Add inverse Uniform and
  Exponential, Marsaglia–Tsang Gamma, Beta, Student t and chi-square
  sampling. Existing version 2 stream coordinates are unchanged (#269, #274).
- Pin the private Git facade's Consus dependencies to the workspace lock
  revision so new consumers resolve the same provider versions.

- `sample_shape` now rescales opposite finite extremes when translation
  around the first observation overflows (#253).

- Move the Moirai adapter and the test-only Mnemosyne dependency from git
  mains to the newest crates.io releases: `moirai-core` and `moirai-executor`
  0.13.0, `mnemosyne-memory` 0.12.0 (Moirai 0.13 uses the same Mnemosyne line,
  so the lock holds one `mnemosyne-memory`; Mnemosyne's own backend still
  carries two `mnemosyne-memory-core` versions). `proptest` moves to 1.12.0 and consus re-locks
  to its current main. `tyche-core`'s runtime dependencies are unchanged.
  Incoming provider qualification now runs Moirai's executor tests on the
  commit the published 0.13.0 crate was built from, and `deny.toml` allows
  only the consus git source. Supersedes #236.

## tyche-core 0.7.14

- Add scalar distribution functions in `distribution` (re-exported at the
  root): `Normal`, `Uniform`, `Exponential`, `Gamma`, `ChiSquared`, `Beta`,
  `StudentT` and `FisherF` implement the sealed `ContinuousDistribution`
  (`pdf`, `ln_pdf`, `cdf`, `sf`, `quantile`, `isf`, `mean`, `variance`);
  `Bernoulli`, `Binomial` and `Poisson` implement the sealed
  `DiscreteDistribution` (`pmf`, `ln_pmf`, `cdf`, `sf = P(X > k)`, and
  `quantile` and `isf` returning the exact smallest `k` for the computed
  function). Each is generic over Eunomia's `RealField`: it evaluates in
  binary64 and rounds once. Constructors validate the parameters and
  return `DistributionError`, so evaluation never fails: NaN gives NaN (a
  discrete quantile `None`), arguments outside the support give the
  limits there, and `quantile` and `isf` give NaN outside `[0, 1]` and
  the support's ends at 0 and 1. Survival functions and inverse survival
  functions solve the upper tail directly, log-densities stay finite where
  densities under- or overflow, and standardized arguments are double
  words whose low word corrects the result to first order. The special
  functions are Eunomia 0.13.13's (eunomia #372 added the densities,
  `erfcx`, `erf_inv` and `erfc_inv` for this release). No allocation.
  `Binomial::pmf` is at most 1, and a Poisson quantile beyond `u64::MAX`
  is `None`. Shape parameters (degrees of freedom, gamma shapes, beta
  parameters) below the normal range are refused as
  `DistributionError::Subnormal`: half of one is rounded, and the
  special functions lose their accuracy there. A gamma shape above `2^46`
  with a scale that is not a power of two, and `F` degrees of freedom above
  `2^46`, are refused as `DistributionError::TooLarge`: their binary64
  argument (`x / theta`, or the beta argument) is then off by so much
  against the distribution's width that the first-order correction no
  longer holds (far tails lose up to 27 ulps near `2^50`, results drift
  from about `1e16`, and by `1e30` distribution functions leave
  `[0, 1]`). At `2^46` the far tails stay within 3.8 ulps (gamma) and 5.5
  (`F`). Chi-square, beta, `t`, binomial and Poisson parameters have no
  such bound.
- Measured against mpmath references at exact binary64 inputs (tests
  `distribution_reference::*`; 1980 forward and 2605 quantile rows from
  `scripts/generate_distribution_fixtures.py`, byte-reproducible and
  cross-checked against SciPy 1.18.1), in ulps: normal within 1.69 (cdf
  1.63, quantiles 1.00), exponential and uniform within 1.00, gamma within
  2.67 for the density and 1.66 otherwise, chi-square within 1.65, beta within 3.49
  (cdf), 3.46 (sf), 3.70 (quantile) and 3.95 (isf), Student `t` within 3.30, `F` within
  3.07, binomial within 3.79 (sf) and Poisson within 2.58 (sf);
  log-densities within 3.22 (units of `2^-53` absolute where the logarithm
  is below 1); discrete quantiles exact. The fixtures include the far
  tails: `t` with `|t|` up to `1e300` (where `nu / t^2` underflows and the
  tail and density come from their leading terms in double-word
  logarithms), `F` arguments whose beta argument is subnormal, and gamma
  roots whose `x / theta` is below `1e-289`. An independent sweep of fresh
  points in review found up to 2.84 ulps for the normal density and 2.47
  for its distribution function at extreme scales, 4.14 for the binomial
  survival function at `n` near `2^53`, 5.59 for the `t` density and 5.50
  for its logarithm near the centre, 3.19 for the gamma density, and 5.16
  for a `t`
  quantile and 4.13 for an `F` inverse survival function (scaled by
  conditioning). Densities
  multiply the gamma or beta density by the change of variables through
  mantissas and exponents, so a density near the ends of the range keeps
  its accuracy while that special-function density is a normal number.
  Three limits remain: a normal quantile `mu + sigma z` that cancels
  carries the error of `z` relative to `sigma z`; a density whose gamma or
  beta density alone is subnormal or overflows (a gamma scale far from 1,
  or an `F` far into a tail) goes through a single-word logarithm, off by
  up to about `|ln f_y| 2^-53` relative, `f_y` the gamma or beta density
  (961 ulps seen; a log-density then loses as much absolutely); and an
  `F` tail whose beta argument is subnormal takes its constant `ln(a B(a,
  b))` as the sum of two single-word logarithms, which cancel when the
  degrees of freedom are far apart: the tail itself loses up to 56 ulps
  (at `1e14`), and the complementary probability carries that tail's
  absolute error (about `50 2^-53`), so where one degree of freedom is
  small it loses relative accuracy as it falls (370 ulps seen at 0.086
  with a degree of freedom of `2.5e-4`, `5e8` ulps at `4.6e-8` with
  `1.3e-10`) and has none below about `1e-14` (degrees of freedom below
  about `1e-16`); it is kept inside `[0, 1]`, as every distribution and
  survival function is.
  0.8.5 removes the last two, and the `2^46` bound, with scaled densities,
  double-word logarithms and double-word arguments from Eunomia. Timings
  on a 2.3 GHz Xeon: normal
  35 to 60 ns (quantile 48 ns, 204 ns in the tail), exponential 3 to
  21 ns, gamma and chi-square 0.18 to 0.52 µs (quantiles 0.7 to 1.7 µs),
  beta 0.21 to 0.70 µs (quantiles 2.6 to 3.8 µs), `t` 0.38 to 2.1 µs
  (quantiles up to 9.4 µs at `nu = 1e9` in the tail and 12 µs at `nu = 1e15`), `F` 0.46 to 1.2 µs
  (quantiles 2.5 to 3.6 µs), binomial 0.40 to 1.3 µs and Poisson 0.20 to
  0.30 µs (quantiles 0.33 to 2.6 µs) (bench `distribution_functions`).
- The `BCa` interval's normal distribution and quantile functions now come
  from the same Eunomia kernels (`erfc` on a double-word argument,
  `erfc_inv`) in place of Tyche's own AS 241 copy, and are more accurate:
  the quantile differs from before on about half of all arguments, by up
  to 7 ulps, and the distribution function on about a quarter, by up to
  1707 ulps near its underflow (`z = -37.5`), each time toward the mpmath
  value. An interval endpoint moves to the neighbouring order statistic
  only when the adjusted probability lies that close to a rank boundary;
  no pinned result changed.
- Eunomia moves to 0.13.13.

## tyche-core 0.7.13

- Add `statistics::information::shannon_entropy(counts, mass)` for fractional
  or integer-valued histogram masses. The shared reduction computes entropy
  in nats with compensated summation and no normalized scratch allocation.
  Hard histogram estimators retain their exact integer count path.

## tyche-core 0.7.12

- Add joint Monte Carlo propagation in `uncertainty` (re-exported at the
  root): `propagate_monte_carlo` draws correlated Gaussian inputs
  `x = μ + L z` from a `CorrelatedGaussian` (a caller-supplied factor with
  the same convention as `propagate_factor_covariance`, rank-deficient
  allowed), runs them through the model and returns a `MonteCarloReport`
  with the sampled mean and covariance, `f(μ)`, and the Monte Carlo
  standard errors of each mean and standard uncertainty from batch
  statistics (JCGM 101 §7.9). `MonteCarloPolicy` runs a fixed number of
  batches or stops adaptively once twice both standard errors are within
  a numerical tolerance, after at least `MIN_ADAPTIVE_BATCHES` (10)
  batches (an adaptive budget below that is refused), and
  `MonteCarloStop` says which. Errors are typed, including a draw that
  overflows the inputs and an output spread too small for the scalar.
  Draw `k` is addressed by `(seed, k)` in the counter stream, so runs
  replay bit for bit and the draws do not depend on batching. `compare_first_order` scores the gap
  between the sampled and first-order mean and standard uncertainty in
  standard errors. No allocation; `O(n s + m²)` per draw. Tests
  `monte_carlo_reference::*` (including
  `nonlinear_normal_square_moments`) and example `monte_carlo_reference`.
- Add `StandardNormal::pair_at`, both Box-Muller variates of one address;
  the first equals `StandardNormal::at`.
- `Covariance` (and so `CheckedMoments`, `ReliabilityCovariance` merges and
  the estimators built on `CheckedMoments`) updates faster with the same
  values: 87 ns per 8-wide observation from 250 ns, 13 ns per
  2-wide from 23 ns, on a 2.3 GHz Xeon (`covariance_throughput`). When
  every rank-one term is a normal product, which a four-value check
  decides, the update no longer copies the accumulator: new values are
  staged in the symmetric matrix's lower triangle and committed, or the
  triangle is restored on overflow, so failed updates stay transactional.
  `ReliabilityCovariance::merge` no longer copies its accumulator either.

## tyche-core 0.7.11

- `propagate_covariance` (and so `variance_budget`'s total) is faster at
  every width, with the same correctly rounded entries: 0.36 µs at 3×3,
  3.6 µs at 8×8 and 19 µs at 16×16, from 0.39 µs, 16 µs and 0.18 ms. Each
  `t_b = C J_bᵀ` is now a double word from Eunomia 0.13.11's new
  `compensated_dot`, and `J_a · t_b` is returned when a certificate proves
  it is the exact entry rounded once. Entries it cannot place (exact zeros,
  exact or near rounding midpoints, which data with few significant bits
  such as small-integer Jacobians hits more often, out-of-range
  intermediates, values below about `2^-947` in `f64`) take the previous
  exact path. An entry whose every term has a zero
  factor (uncorrelated outputs) is now `+0` after an `O(n)` check against
  each output's correlated support, without the exact path (0.7.10
  followed the exact path's signed-zero rule, which could rarely give
  `-0`): 16 µs for an uncorrelated 16×16 model, from about 0.4 ms. When a
  term could have all three pairwise products overflow, every entry takes
  the exact path, so the same inputs are refused as in 0.7.10.
- The peak stack use when an entry takes the exact path rises from about
  `5n²` to `8n²` scalars at `n = m` (64 KiB for `f64` at 32, 1 MiB at 128).
- Eunomia floor 0.13.11.

## tyche-core 0.7.10

- Add first-order uncertainty propagation in `uncertainty` (re-exported at
  the root): `propagate_covariance` (`J C Jᵀ` for a dense covariance),
  `propagate_factor_covariance` (`(J L)(J L)ᵀ` for a factor whose columns
  are independent unit sources, rectangular or rank-deficient),
  `variance_budget` / `VarianceBudget` (the signed direct and cross terms
  `g_k C_kl g_l` of one output's variance and each input's correctly rounded
  share, with a total equal to the propagated variance bit for bit), `validate_covariance` /
  `CovarianceRank` (finite, exactly symmetric, positive semidefinite to
  rounding, with the numerical rank) and
  `PropagationError`.
- Every contraction goes through Eunomia's correctly rounded `fused_dot`
  (added in 0.13.9 and made cheap for short rows in 0.13.10, the new floor).
  Each dense output entry is one correctly rounded sum of the exact
  products `J_ak C_kl J_bl`; the factor form rounds `B = J L` entry by entry
  and then each Gram entry `B_a · B_b` once. Cancellation keeps the exact residual
  (`J = [2^53, 1, -2^53]`, `L = [1, 1, 1]ᵀ` gives variance 1, not 0), and
  products that overflow alone but cancel are kept rather than refused; a
  term whose pair product `J_ak J_bl` overflows or underflows is split on
  another pair of its three factors, so a term is refused only when all
  three pairwise products overflow. `variance_budget` also refuses an
  out-of-range individual term or share.
  This replaces draft #214's interim policy of refusing absorbed summands
  (eunomia #316).
- Validation scales the covariance to its correlation matrix `R` and accepts
  it when Cholesky of `R + δI`, `δ = n (n + 5) ε`, completes: by Higham's
  backward error bound this refuses only eigenvalues below about `-δ/2`, so
  rounded rank-deficient covariances pass, and the test is scale-free. The
  rank comes from pivoted Cholesky of `R` with the same tolerance. NaN is
  refused in every comparison and a zero-variance input's whole row must be
  zero. The propagated matrix itself is not certified PSD.
- Shapes are const generics over shape-independent slice kernels; nothing
  is allocated. A `propagation` benchmark compares naive, dense and factor
  forms at 3, 8 and 16 inputs.

## tyche-core 0.7.9

- Add `BootstrapIntervalPolicy::bca` and `BcaInterval`: bias-corrected and
  accelerated intervals for every supported scalar type (endpoints in the
  replicate type, diagnostics in binary64, read through accessors). Bias
  uses the midrank proportion below the estimate; acceleration uses the
  jackknife skewness; endpoints are exact type-1 ranks of the adjusted
  binary64 probabilities, or the policy's rational ranks when both
  corrections are exactly zero. New refusals join `BootstrapIntervalError`:
  `InsufficientJackknife`, `Jackknife`, `DegenerateBias` and
  `SingularAdjustment`.
- The standard-normal quantile behind BCa is Wichura's AS 241 with a Halley
  step in the tails (within four ulps of a 200-bit reference down to the
  smallest subnormal), replacing #208's 80-step `erfc` bisection.
- Add `StratifiedBootstrap` and `StratifiedError`: count-preserving
  resampling within contiguous strata on global draw addresses; one stratum
  replays the IID design.
- Salvaged from draft #208 and reviewed against current `main`.

## tyche-core 0.7.8

- Add `BootstrapIntervalPolicy` with equal-tail `percentile` and `basic`
  bootstrap confidence intervals over borrowed sorted replicate statistics,
  using the exact type-1 empirical rank, plus `BootstrapConfidenceInterval`
  and `BootstrapIntervalError` (`#[non_exhaustive]`, so BCa can add its
  refusals in a patch). Basic endpoints are correctly rounded, including when
  doubling the estimate overflows: that path computes `2(t - Q/2)` with one
  rounding instead of a nested subtraction.
- Add `Bootstrap::evaluate_into` and `BootstrapEvaluationError`: evaluate a
  caller statistic over whole rows (paired data stays paired) into
  caller-owned output, with replay-stable replicate addresses and a
  committed success prefix on failure.
- Add `MovingBlockBootstrap` and `MovingBlockError` (also at the root): non-circular
  fixed-length moving blocks for ordered series. Starts reuse the ordinary
  bootstrap counter addresses, so length one replays the IID design.
- Add `CheckedMoments::iid_mean_standard_error`, computed as
  `sqrt(M2 / ((n - 1) n))` with the count product formed exactly in `u128`
  (one division and one root, valid past `n = 2^32`; exact power-of-two
  rescaling keeps binary32 finite up to the largest count).
- Salvaged from draft #208 and reviewed against current `main`; closes the
  M-study-schema interval exit (`resampling_reference` test and example).

## tyche-core 0.7.7

- Add `Permutation` (Fisher–Yates `shuffle_in_place` and `fill_into`) and
  `Subsample` (`scan_into`, selection sampling in `O(n)` draws with `O(1)`
  storage, and `floyd_into`, Floyd's algorithm in exactly `k` draws), with
  `PermutationError`. Every draw is an exact multiply-high rejection of a
  counter word at a stable `(seed, replicate, draw)` address in its own stream
  domain, so shuffles and samples without replacement replay bit for bit, are
  exactly uniform, and allocate nothing. Frozen replay vectors pin stream
  version 2. Together with `Counter::unit`, `Categorical` and `Bootstrap`
  these cover the generators RITK needs to retire `rand` (#220).

## tyche-core 0.7.6

- `Parameter::map_unit` keeps the documented exclusive upper bound: a
  coordinate just below one that rounds to `upper` (binary32 narrowing or the
  affine map) now returns the largest value below `upper`, via Eunomia
  0.13.8's `RealField::next_down`. Latin hypercube unit coordinates are
  clamped below one for the top stratum's largest jitters (#218). In-range
  values and replay vectors are unchanged. Requires `eunomia` 0.13.8.
- Add `ElementaryEffects::from_signed_steps` and `from_signed_steps_outputs`,
  which divide each response difference by that step's signed size, so
  trajectories with `-delta` steps give correctly signed effects (#215). The
  uniform-`delta` constructors are documented as the all-positive case.
- Add `ConformalQuantile` and `ConformalCalibrator::quantile_in_place` and
  `quantile_sorted`, which return `Unbounded` when `ceil((n+1)(1-alpha)) > n`
  instead of under-covering with the largest score, and compute the rank
  exactly in integers from the stored `alpha` (#217). A decimal `alpha`
  stored slightly low, such as 0.3, can select one rank higher than decimal
  arithmetic (more conservative). The capped `calibrate_in_place` and
  `calibrate_sorted` keep their 0.7 values bit for bit and are documented as
  superseded.
- `Parameter::map_unit` maps an interval wider than the largest finite value
  through its half-width instead of returning infinity or NaN.

## tyche-core 0.7.5

- Fix type-7 `linear_quantile` interpolation losing or flipping the sign of
  results near zero between opposite-sign endpoints (#224). Between endpoints
  of opposite signs, the weighted sum `l·c + u·r` now goes through Eunomia
  0.13.7's correctly rounded `RealElement::fused_product_sum` instead of a
  rounded endpoint sum or difference: binary64 results are correctly rounded
  for power-of-two denominators where either weight has at most 53 bits (every
  binary64 probability, including those below one half), within one ulp with
  the sign kept for other denominators below 2^53, and keep the exact signed
  midpoint imbalance with a correctly rounded weight beyond that. Same-sign endpoints, which cannot
  cancel, take one fused multiply-add and are 25% faster than 0.7.4 on the
  new `quantile_interpolation` benchmark; the pair straddling zero costs about
  41 ns instead of 17 ns. binary32 is evaluated in binary64 and rounded once
  more, as before. Applies to `SortedSample` and `SelectionSample`, `median`,
  `linear_quantile_with` and `linear_fraction`. Requires `eunomia` 0.13.7.
- `Covariance::pearson` clamps a finite rounded correlation beyond `[-1, 1]`
  to `±1` instead of returning `Unrepresentable` (#216). Exactly linear data
  returns `±1`, matching NumPy `corrcoef` and `CorrelationScreening`.
- Document `linear_quantile_f64` on `SortedSample` and `SelectionSample` as
  superseded by `linear_quantile_with`, which takes either probability type;
  it is planned for removal in 0.8.0.
- [internal] One compensated-summation step serves the shape and entropy
  estimators.
- Correct Morris screening's `sigma` to use the sample denominator `n - 1`
  (#219), matching SALib. For the same nonconstant effects, `sigma` increases
  by a factor of `sqrt(n / (n - 1))`; recalibrate thresholds based on the
  old population statistic. `mu`, `mu_star`, and Saltelli are unchanged.

## tyche-core 0.7.4

- Aggregate singleton entropy contributions with exact multiplicities, so dense
  label histograms with many single-count bins stay compensated and fast
  (#234).

## tyche-core 0.7.3

- Count validated equal-width histograms through a direct integer classifier:
  dense integer labels are counted in one pass with verified endpoints,
  bounded integer histograms are remapped in place, completed counts are reused
  for reduced-range and constant axes, and finite point masses are recognized
  before speculative category counting (#231, #233). Equal-width semantics,
  nonfinite error positions and results are unchanged.

## tyche-core 0.7.2

- Specialize single and bivariate hard histogram traversal, including
  constant axes; optimize validated equal-width bin classification while
  retaining representable-edge corrections and the binary-search fallback.
- Compute entropy directly from integer counts using compensated summation
  and exact marginal count reductions.

## tyche-core 0.7.1

- Preserve the 0.7.0 concrete `linear_quantile(EmpiricalProbability)` and
  `linear_quantile_f64(UnitProbability)` methods on sorted and selection
  samples (#229).
- Add checked equal-width hard histograms and Shannon information estimators,
  including compensated entropy summation and exact marginal counts (#230).
- [internal] Split `statistics/order.rs` into `order/` submodules (errors,
  probabilities, sorted and selection views, interpolation); public paths are
  unchanged.
- Require Mnemosyne 0.11 and re-lock onto Moirai `efbcafd`, whose
  `moirai-core` 0.12.1 needs it. Mnemosyne types stay out of Tyche's public
  API, so no Tyche source or result changes.

## tyche-core 0.7.0

### Breaking

- [major] Public sampling and statistics bounds use Eunomia 0.13. Direct
  consumers upgrade Eunomia together with Tyche. Eunomia 0.13 admits
  `Complex<T>` as a `NumericElement` only for a real component, renames
  `AbsoluteTolerance::ZERO` to `ZERO_TOLERANCE`, makes `I8`/`I16`/`I32`
  division by zero panic, saturates signed `abs(MIN)` and rounds `UnitScalar`
  conversions once. Tyche names none of these items, so no Tyche source,
  algorithm or result changes; the bump reflects the Eunomia traits in Tyche's
  public bounds.
- [major] The private adapters and facade (`tyche-moirai`, `tyche-consus`,
  `tyche-uncertainty`) move to 0.5.0 with the core they re-expose.

## tyche-core 0.6.2

- Add `SelectionSample` with explicitly named empirical, floor-rank, linear
  and midpoint selection APIs, plus `UnitProbability` with checked fraction
  and percent constructors. Reuse partitions for batched floor-rank queries
  without allocating or sorting the full sample (#221).
- Preserve representable interpolation results across extreme magnitudes,
  cancellation and subnormal rounding. Qualify rational and floating
  probabilities against independent exact arithmetic and NumPy references.
- Preserve the 0.6.1 upper-tail ranks, `floor_quantiles_in_place` and
  `linear_fraction` APIs, including the latter's exact binary-rank convention.

## tyche-core 0.6.1

- Add exact upper-tail ranks, explicit floor and type-7 quantiles and allocation-free selection for unsorted samples (#221).

## 0.5.0

### Breaking

- [major] Public sampling and statistics bounds use Eunomia 0.12. Direct consumers upgrade Eunomia together with Tyche. The core crate ships independently of the integration wrappers.

### Fixed

- [patch] Preserve squared Pearson correlation when the accumulated centered
  sums are finite and nonzero but their products overflow, underflow to zero,
  or lose bits as subnormals. Report finalization now normalizes exceptional
  products by powers of two in the selected scalar. Identical nonconstant
  coordinates report one while the centered sums stay finite and nonzero
  (two observations at `-s` and `s`: powers of two `s` from 2^-537 to 2^511 in
  binary64, 2^-75 to 2^63 in binary32), where a product outside the ordinary
  range made the previous quotient report zero; beyond that range the sums
  themselves overflow or round to zero and the index is zero.
  Public APIs, accumulator layout, observation order and the ordinary-range
  arithmetic are unchanged.

## Unreleased (0.6.0 release candidate; publication pending)

- [minor] Planned 0.7: versioned binary64 study archives through Consus with manifest-last logical completeness, shape/replay identity and provider CRC-32.

- [verification] Retire retained-member prediction acceptance after native doctest, numerical exits and mutation qualification. Require the existing pinned bagging mutation workflow to pass on the publishing revision before trusted publication; no gate waived.

- [verification] Add the explicitly required method-level retained-member prediction doctest with independently calculated integer predictions; previous native ordered-error mutation and both full mutation lanes passed. No production arithmetic or release change.

- [verification] Qualify lazy retained-member iteration, exact model-call count and first-error termination; independently reverse traversal as a negative control. Scratch mutation receipt passed at preceding candidate; new native assertions pending.

- [minor] Expose allocation-free retained member predictions and reuse the iterator for checked mean aggregation.

- [verification] Named milestone exits, independent bagging example and full bagging mutation run passed at reviewed candidate (8 caught, 4 unviable, no missed); retire six completed correctness/verification board entries with exact receipts. Remaining release gates are explicitly open.

- [verification] Execute both named milestone exits and counter parity explicitly; freeze independent integer replay witnesses in the bagging example and rerun the existing bagging mutation workflow on package version changes. No production algorithm change.

- [verification] Run positive and negative synthetic receipt fixtures in the release candidate gate; actual registry installation remains separate.

- Release qualification: reuse the independent archive numerical witness for a fresh registry install after trusted publication, with exact lock source, archive checksum, source revision and replay checks. No production API change.

- [verification] Add pinned incoming scalar, executor and format qualification; archive/MSRV and registry SemVer rehearsal passed at prior candidate; Helios and CFDrs source CI green. Incoming native and final registry qualification remain pending.

- [verification] Rehearse 0.6.0 package and publish dry run, compare against the locked published registry baseline, and test a fresh external archive consumer at the declared Rust floor. Initial archive and Kwavers source red/green passed; strengthened qualification and remaining handoffs pending.

- [minor] Expose the existing allocation-free `CheckedMean` for mean-only consumers, without a variance representability requirement. Native mean-only qualification passed; product adoption pending.

- [verification] Qualify F22 adapter seeded replay across worker counts and orderly filesystem reopen with exact bytes; native three-platform qualification passed.

- [major] Remove the unchecked `Moments` accumulator and both public exports. Use `CheckedMoments` (also available at the crate root), handle typed update/merge errors, and preserve historical timings through pinned predecessor worktrees.

- [verification] Add isolated registry-v1 and candidate-v2 consumer replay migration witnesses and cross-version rejection.

- [major] Correlation screening uses checked shared covariance arithmetic and fallible transactional updates; retains the squared-index convention.

- [patch] Share standard-deviation finalization between checked scalar moments and Morris, preserving representable roots of underflowing population/sample variance.

- Recenter translated means exactly after comparable opposite-sign cancellation, preventing loss of small subsequent cross-products. No additional accumulator state; qualification pending.

- [major] Morris screening uses shared checked moments and absolute mean; transactional updates now return a typed error while retaining the population standard-deviation convention.

- [major] Saltelli Sobol updates use checked translated scalar moments and reject nonfinite or out-of-range rows transactionally; `OnlineEstimator::accumulate` now exposes a typed update error.

- [major] Bagged prediction uses the shared checked translated mean step, with typed model/aggregation errors and no second-moment arithmetic.

- [minor] Add checked batch population skewness and excess kurtosis with normalized shared moments.

- [minor] Extend fixed relative reliability weighting to multivariate covariance; scalar reliability moments reuse the width-one implementation.

- [major] Route ensemble summaries through checked scalar moments; arithmetic failures now return CovarianceError instead of silently producing invalid summaries.

- [minor] Expose checked scalar frequency updates through the existing covariance kernel and deliver the named M-statistics executable reference.

- [minor] Add unscaled median absolute deviation for validated sorted samples without a deviation buffer.

- [minor] Add checked scalar moments as a transparent width-one covariance facade, with explicit arithmetic failure and standard deviation policies.

- [minor] Add validated borrowed sorted-sample statistics with exact rational empirical ranks, median and empirical IQR.

- [minor] Add scalar reliability-weighted moments with a stable sample denominator and effective sample size; share the translated centered-product kernel with ordinary/frequency covariance.

### Breaking

- [major] Stream version 2 separates bounded rejection retries from logical draw offsets; rejected bootstrap and categorical replay changes. Non-rejected words are unchanged. No package version is bumped by this candidate.

### Added

- [minor] Add positive integer frequency-weighted covariance through the existing checked Chan recurrence. Counts and population/sample denominators reflect literal multiplicities; no reliability or importance weighting claim.

- [minor] Checked fixed-width streaming covariance with transactional updates,
  Chan partition merging, explicit denominator policies and signed Pearson
  correlation; typed nonfinite, insufficient-sample and arithmetic failures.
  First-observation-relative means preserve the NIST NumAcc1 spread in
  binary32; add certified and independent integer, large-offset, range and
  allocation regressions. The origin costs one additional scalar per coordinate.
  Singleton updates and partition merges share a statically dispatched
  rank-one kernel; singleton updates no longer explicitly materialize a zero
  cross-product matrix. A comparative release instrument reports sample timing
  spread and actual accumulator size; hosted timing and integration CI receipts are recorded in the checklist.

### Fixed

- [patch] Tighten the eight-member bagging regression to its derived rounding tolerance and qualify detection of a deliberately perturbed mean. Production prediction arithmetic and replay are unchanged.

- [patch] Share the correlation rounding-bound helper within the integration test harness; retain the private unit-test witness and clarify its first-order midpoint approximation.

- [patch] Use centered population moments for the Sobol denominator. Small response differences now survive a large common offset in both supported precisions.

### Changed

- [patch] Follow the Consus provider to 0.4.0. `consus-core` and `consus-zarr`
  move from 0.3.0 to 0.4.0 and the lock resolves them at the published
  0.4.0 revision, so the two edges and the rest of the Consus cohort agree
  on one identity. Consus 0.4.0 changes the public HDF5 async reader
  bounds; Tyche reads no HDF5 async surface, so no caller migrates.

- Close the shared workflow-pin integration with exact PR CI `32343473062`,
  Pages build `32343473408`, post-merge CI `32343825023`, Deploy mdBook
  `32343825746`, dynamic Pages `32343823918`, and live HTTP 200 evidence.

- Refresh the Pages caller to Atlas reusable workflow `20c9398`, retaining the
  `tyche-core` executable book gate and its existing toolchain/output inputs.

- [patch] Split the sensitivity estimators into dedicated correlation,
  elementary-effect, and Sobol modules; each module stays below the repository
  file-size target while the public re-export surface remains unchanged.

### Added

- [minor] Expose retained `BaggedModel::fitted_members` for any trainable-model
  target; only mean prediction requires `RealField`. No change to fitting,
  state layout, resample order or prediction arithmetic.
- [minor] Trainable-model seam for ensemble bagging: `TrainableModel` fits on
  a resample and returns retained trained state, `Bagging` fits one model per
  `Bootstrap` replicate, and `BaggedModel::predict` averages the retained
  members without refitting. Resamples come from the provider's bootstrap
  schedule, so `SplitMix64::VERSION` governs replay; no new random stream is
  added. `Bagging::fit` reserves its resample buffer and member storage before
  any member fits and returns `BaggingError::ResampleAllocation` or
  `BaggingError::MemberAllocation` where an allocation is refused.
- Morris elementary-effect screening: `ElementaryEffects::from_steps` reduces
  a validated trajectory (one perturbation per parameter, strictly positive
  step) to per-parameter effects, and `MorrisScreening` accumulates them into
  a `MorrisReport` with `mu`, `mu_star`, and `sigma`. Two effects per
  parameter are required so `sigma` is defined.
- Saltelli first- and total-order Sobol' index estimation: `SobolIndices`
  folds one A/B/`A_i^B` row triple at a time and `SobolReport` exposes
  `S_i = sum(f(B)(f(A_i^B) - f(A))) / (N V)` and
  `S_Ti = sum((f(A) - f(A_i^B))^2) / (2 N V)` with unit-interval clamping.
  Independent A and B matrices are required; the integration tests draw them
  from distinct `UserDomain`-tagged `Counter`/`SplitMix64` streams.
- Multi-output correlation, Morris, and Saltelli reports: add an `OUTPUTS`
  const-generic dimension with allocation-free `update_outputs` methods while
  preserving the scalar APIs as the default specialization. Value-semantic
  two-output laws cover each output independently.
- Book chapters for moments, parameter spaces, Sobol sequences, sensitivity
  screening, and the Atlas stack position are now delivered prose.

### Distribution

- Publish `tyche-core` through a tag-gated crates.io Trusted Publishing
  workflow. Committed stack-local source overlays no longer affect standalone
  package resolution.
- Keep the Consus adapter, Moirai adapter, and facade private in Cargo
  metadata; only `tyche-core` is currently a publishable registry artifact.

### Fixed

- [patch] Corrected stale `"0.5.0"` version requirements for `moirai-core` and
  `moirai-executor` in the workspace; the upstream crates are `0.4.0`, so
  `Cargo.toml` now declares `"0.4.0"` to match. Tests and benchmarks now
  discover their targets.

### Breaking

- Counter streams now require an explicit typed domain and algorithm policy;
  Latin-hypercube and standard-normal samplers require explicit
  `SplitMix64`. Seeded vectors change to remove cross-algorithm coordinate
  aliases. See ADR 0003.
- `Study::sample` now preserves its typed `SampleIndexError`, and the Moirai
  adapter reports a malformed public `Design` implementation as
  `DispatchError::DesignContract` instead of entering a contained panic path.
  See ADR 0002 for migration details.

### Fixed

- Separate Latin-hypercube stride, offset, jitter, and normal-transform
  counter domains; native `f32` normal sampling no longer narrows uniforms
  generated in `f64`.
- Conformal ranks now compute in the caller's scalar precision, and sorted
  calibration scores support allocation-free borrowed quantile selection.
- Pin the Moirai adapter to revision `91c802e`, whose final scoped-dispatch
  completion handshake prevents a waiter from destroying scope state while the
  completing worker still holds a reference to it.

### Changed

- Eunomia now resolves through its canonical versioned Git contract. The
  lockfile remains the reproducible revision pin without creating a distinct
  revision-qualified provider identity in consumers.
- Helios, CFDrs, and Kwavers consumer boundaries now delegate reproducible
  normal sampling, Latin-hypercube and fixed Sobol designs, conformal
  calibration, moments, and correlation screening to Tyche without retaining
  local algorithm copies. Kwavers retains its geometry and physics mappings.

### Added

- Deterministic `Bootstrap` resampling validates population and resample sizes,
  provides random-access indices, fills caller-owned output, and shares the
  exact multiply-high reducer with categorical sampling. The provider owns
  index generation; percentile interpolation remains a consumer policy.
- Uniform categorical sampling with exact multiply-high rejection, borrowed
  or owned validated discrete masses, native-precision weighted inverse-CDF
  sampling, and support-checked discrete importance ratios. Repeated draws are
  allocation-free. See ADR 0005.
- Fixed and runtime one-through-three-dimensional random-access Sobol designs,
  explicit validated sequence ranges, unscrambled and versioned digital-shift
  policies, typed dimension/output failures, and an allocation-free row-major
  fill over one const-generic kernel. See ADR 0004.
- Nonzero stream versions, sealed ZST domains and algorithms, exact replay
  vectors, and a Criterion counter/design performance instrument.
- Four-crate dependency-inverted Tyche workspace.
- Random-access Latin hypercube and counter-addressed uniform/normal streams.
- Cow metadata, const-generic spaces, GAT model responses, ordered moments,
  explicit variance policies, honest correlation screening, and corrected
  conformal rank.
- Borrowed Moirai and Consus adapters, proofs, tests, and documentation.
- Exact-width Latin-hypercube counts and committed nextest time budgets.
