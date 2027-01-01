# Tyche statistics and uncertainty roadmap to 1.0

Planning baseline: Tyche default `fa50fbdfcb90e479c16cc9c594ee89dca2d290f7`; published core 0.5.0 receipt in [gap audit](../gap_audit.md); private adapters/facade 0.4.0. These are planned targets, not releases or passed tests. [Milestones](../backlog/milestones.md) · [Backlog](../backlog.md) · [Checklist](checklist.md).

## Scope and ownership

Tyche owns statistical semantics (estimators, sample/population/weighted policies, covariance, distributions, inference, resampling, uncertainty budgets, propagation, reproducible experiments). Consumer-specific selection of estimator, interval coverage, measurement model, likelihood, acquisition physics and clinical thresholds stays with the consumer. Keep arithmetic primitives in Eunomia, dimensional semantics in Aequitas (SI and non-SI), array storage and generic tensor reductions in Leto/Coeus, decomposition/linear solves in Athena, derivative generation in Coeus, execution in Moirai and persistence in Consus. Core must stay no_std + alloc, safe, no runtime/persistence, no Python production dependency, with statically dispatched scalar/policy types. Do not introduce a Tyche→Coeus/Athena/Leto dependency in core; first inspect graph and place any needed integration in a separately gated adapter or consumer. Do not move axis kernels blindly: use a shared estimator contract or provider reducer where that preserves device residency, layout and performance. Physical models and numerical discretization error estimators stay in their owners. Tyche reports error sources without equating roundoff, truncation, model discrepancy, bias and stochastic uncertainty.

## Release ladder

Version numbers below are core package targets; adapters keep independent version and publication decisions. Patches only compatible repairs, documentation, qualified optimizations and regression fixes; never put a new estimator or changed replay/API contract in a patch. New compatible capabilities and intentional pre-1.0 breaking corrections belong in minors (label breaking changes [major] on the board). Cut 0.5.x patches from the released 0.5.0 line; main already contains unreleased changes. Unneeded patch versions are skipped, not manufactured. Every sprint has one owner, exact base, capability tests, docs, consumer acceptance where relevant, performance evidence and review. No automatic version bump merely for an empty sprint.

| Target | Scope | Patch follow-ups (only if warranted) |
| --- | --- | --- |
| 0.5.1 | Released-core correctness/replay and registry receipt, compatible repairs only | 0.5.2: additional compatible numerical repairs |
| 0.6.0 | Existing UQ closure; stable moments, covariance, weighted and robust summaries, exact quantile policies; remove unsupported claims | 0.6.1: numeric extremes; 0.6.2: first consumer/performance corrections |
| 0.7.0 | Reproducible resampling/intervals and versioned study schema; preserve manifest-last logical completeness | 0.7.1: bootstrap/replay fixes; 0.7.2: archive/consumer fixes |
| 0.8.0 | Measurement uncertainty, covariance validation, first-order propagation and joint-output covariance (propagation, budgets and PSD validation shipped early in 0.7.10; units remain) | 0.8.1: units/range/PSD repairs |
| 0.8.2 | Compatible fixes to 0.8 only, if needed; nonlinear features do not enter here | — |
| 0.9.0 | Joint-distribution Monte Carlo propagation, nonlinear diagnostics, uncertainty budgets and coverage | 0.9.1: sampling/coverage fixes; 0.9.2: consumer corrections |
| 0.10.0 | Distribution functions, inference and regression statistics; explicit supported parity subset | 0.10.1: tail/solver/degenerate-case repairs |
| 0.11.0 | Cross-Atlas consumer migration, provider integration and deployment qualification; complete supported parity matrix | 0.11.1: integration fixes; 0.11.2: release/documentation corrections |
| 1.0.0-beta.1 | Freeze documented surface, unit/shape/error/replay contracts and supported package graph | further beta only for reviewed changes |
| 1.0.0-rc.1 | Re-run all gates against exact archived release candidate and clean consumer installations | rc.2 if repaired |
| 1.0.0 | Stable contract, authority-gated release | 1.0.x compatible corrections; 1.1.x additive extensions |

0.10.0 and 0.11.0 are valid SemVer minors before 1.0; they are not decimals. Full SciPy/Statsmodels/R parity is a long-term program, not a blanket 1.0 promise. Survival analysis, mixed-effects models, GLMs beyond explicitly qualified models, Bayesian posterior inference/MCMC, spatial statistics, time-series econometrics and advanced multivariate inference remain post-1.0 candidates unless a named consumer and reviewed milestone justify adding them.

## Capability sprints and acceptance

### 0.6.0 — statistical foundation
- Univariate/pairwise/multivariate online and batch mean, population/sample variance and standard deviation, signed Pearson, covariance, weighted moments (frequency vs reliability weights, denominator explicit), mergeable accumulators and count overflow. Min/max, median, MAD, IQR, quantile method, skewness/kurtosis estimator conventions. Finite/nonfinite, missing and empty policies explicit; constant correlation undefined, not fabricated zero. Allocation-free streaming; exact quantiles need caller-owned scratch or explicit allocation; approximate quantiles must carry their approximation contract.
- Audit the existing correlation clamp, Sobol denominator and RNG retries; close or reject claims with independent evidence. Preserve existing bagging fit retention and sensitivity tests. Changing seed/replay law requires versioned stream and migration notes; never silently rewrite golden vectors.
- Tests: NIST StRD univariate datasets, exact rational data and weighted duplicates; large common offsets, extreme exponents, subnormals, signed zero, singleton and constant arrays, cancellation, chunk partitions and native f32/f64/F32/F64. Check permutation/merge within derived FP bounds, not unjustified bit equality. Verify no extra allocations and compare throughput with current provider.

### 0.7.0 — inference from samples and reproducible study artifacts
- Consolidate existing Bootstrap with percentile quantiles, deterministic percentile/basic and qualified BCa intervals (explicit jackknife/influence and degeneracy rejection); paired, stratified and block resampling only with explicit exchangeability assumptions. Differentiate confidence, prediction, tolerance and coverage intervals. Standard errors, effective sample size under defined weights, finite-sample correction; no universal independence assumption. Preserve ConformalCalibrator coverage assumptions.
- Implement TYCHE-005 versioned Consus manifest-last schema with input distributions, covariance, units, estimator/version, seed/replay identifiers, provenance and payload digest; reader validates corrupt/missing/reordered payloads. No crash-durability claim without Consus support.
- Tests: enumerated small bootstrap resamples, hand quantiles and ties, paired dependence, independent SciPy reference and seeded coverage tests with binomial acceptance bands; malformed schema and interruption fixtures; replay across worker counts. Do not call a sampled interval an exact confidence bound.

### 0.8.0 — first-order propagation
- Explicit input estimates, standard uncertainties, correlations/covariance, units, optional degrees of freedom, source IDs, measurement corrections and model provenance. Distinguish Type A/B evaluation from random/systematic effects; preserve shared calibration sources. No automatic independence, no silent NaN or arbitrary diagonal jitter. Validate finite, symmetric positive-semidefinite covariance (rank-deficient allowed); specify scale-aware tolerances and typed refusal for invalid matrix, incompatible units or unsupported derivatives. Roundoff clamps require a justified bound.
- Borrowed fixed-size and dynamic covariance/Jacobian views; scalar and vector output. Use caller-supplied gradients/Jacobians (analytic, Coeus AD or separately qualified finite difference) with units output/input. Standardize coordinates with positive scale factors to keep heterogeneous covariance dimensionally meaningful; C_ij has units U_i U_j; Jacobian J_ki has units V_k/U_i; output covariance has V_k V_l. Propagate via J C J^T, standard uncertainty sqrt(diagonal), cross-covariance, budget contributions including signed cross terms; report effective degrees of freedom and expanded uncertainty only under applicable model assumptions. Bias correction and deterministic interval/worst-case bound distinct from stochastic covariance. Do not add uncertainties linearly except a documented bound.
- Required fixtures: x−y with equal sigma=2 and rho=+1,0,−1 gives variance 0,8,16; matrix J=[[1,2],[3,-1]], C=[[4,1],[1,9]] gives [[44,-1],[-1,39]] (independent integer calculation); validate symmetric singular covariance; reject indefinite covariance [[1,2],[2,1]]; mixed unit transform (mm→m, Hz→kHz, Celsius vs Kelvin differences); extreme scaling and cancellation with high-precision reference. Test differentiable models at zero derivatives and flag linearization as an approximation, not certainty. 
- Use JCGM 100 and 102 and GUM-6 as reference; review 2026 nonlinearity amendment before making any conformance claim.

### 0.9.0 — nonlinear uncertainty propagation
- Joint distributions with explicitly specified dependencies (correlated Gaussian first, independent supported marginals; additional copulas only with a stated contract). Use versioned Tyche streams, Athena factorization via adapter/caller where needed, support semidefinite factorization and reject impossible correlations. Reproducible indexed draws, no hidden global RNG, deterministic reduction/replay. Chunked streaming moments and quantiles with memory contracts; finite/bounded adaptive sampling, Monte Carlo standard error and stopping reason. Document distribution/interval choice and independent vs QMC error estimates; no iid error bar for deterministic Sobol points. Expose nonlinear diagnostics via comparison of first-order and sampled propagation, optional second-order Taylor only with explicit Hessian and justified approximation. Error budget: sampling, parameter, calibration, model discrepancy and numerical errors separately.
- Tests: affine normal exact covariance; X~N(0,1), Y=X² gives mean 1, variance 2 while first-order derivative at zero gives variance 0; lognormal moments; correlated product exact Gaussian moments; bounded/unbounded/invalid cases; repeated stream seeds, covariance and empirical coverage with predeclared statistically justified tolerances, no cherry-picking; fixture fails when correlation sign or unit conversion is mutated. Compare against independent high-precision/Python JCGM examples; record actual Monte Carlo uncertainty.

### 0.10.0 — distributions, inference and statistical regression
- Scalar probability/log-PDF/PMF/CDF/survival/quantile for normal, uniform, Bernoulli/binomial, Poisson, exponential, gamma, beta, Student-t, chi-square and F; specify parameterization, support, tails, endpoints, invalid/overflow policy. Reuse Eunomia special functions or extend there; no duplicate gamma/beta kernels. Versioned sampling laws only when implemented and validated.
- One-/two-sample/paired t tests (Welch vs pooled), proportion tests, chi-square, one-way ANOVA, Mann–Whitney/Wilcoxon with explicit exact/asymptotic/tie policy, Pearson/Spearman, effect sizes, confidence intervals, multiple-comparison Holm/BH with their assumptions; power/sample-size calculations for declared designs. OLS and WLS/GLS (qualified subset), residuals, covariance of coefficients, rank deficiency, leverage, prediction vs mean intervals; use stable QR/SVD via Athena or supplied factorization, never normal equations by default; define intercept, df, weights and robust covariance contracts. Generic Fisher information and covariance/Jacobian transform for CRLB; domain estimators stay in consumers.
- NIST StRD certified linear regression and ANOVA cases; rank-deficient and ill-scaled regression; independent SciPy/R/Statsmodels versioned fixtures for p-values, tails, CDF/PPF inverse, ties and effect sizes; exact enumeration where possible. Verify coverage/type-I error in independent seeded simulation with uncertainty bounds. Record unsupported variants rather than returning plausible values.

### 0.11.0 — Atlas-wide consolidation and supported-surface qualification
- Inventory all active Atlas members at pinned gitlinks and remote defaults; classify every production statistical call as Tyche-owned, domain-owned, tensor/device-owned or justified exception. Identify imports, direct third-party stats libraries, duplicated algorithms and misleading names. Record callsites, feature graph, units, estimator/replay semantics, current evidence and owner. Migrate in dependency order after provider qualification; remove the local duplicate in the same PR, preserve public intent, update docs and consumer regression. No compatibility alias that keeps incorrect physics/statistics callable.
- First wave: Kwavers bootstrap CI (actual local code in `kwavers-analysis/src/signal_processing/estimation_bounds.rs`), general moments, covariance/error propagation for strain and pressure calibration, correlation metrics; CFDrs `cfd-math/src/iterators/statistics.rs` and robustness; RITK `ritk-statistics` (image/ROI semantics stay RITK). Helios already uses normal sampling; audit noise/registration/dose and uncertainty endpoints. Next wave: Electra component tolerances, Hyperion Monte Carlo tally uncertainties, Proteus property uncertainties, Harmonia coupled model covariance, Panacea PK/PD parameter evidence (Panacea is not assumed registered at this baseline), Asclepius response-model inputs. These latter candidates require source inventory before migration. Audit remaining members too; no forced dependency where no statistical semantics exist.
- Leto/Coeus statistical tensor APIs and reductions: retain native device execution, autograd and axis/broadcast rules; qualify shared semantics, no host transfer just to call Tyche. Athena retains numerical factorization; Aequitas retains typed units. Build graph remains acyclic; evaluate optional adapters and registry closure separately. Keep core free from platform runtimes.
- Run exact-source consumer red/green fixtures and installed-crate tests; record pinned provider, consumer commit, features, platform, tests and performance/allocation comparison. Existing F01/F04/F11/F22 gates are not superseded. Consumer owner must sign off non-equivalent estimator policy changes.

## Validation and documentation policy (every sprint)

1. Before code: state mathematical estimand, input/output units, domain and assumptions, error semantics, supported precision, reference and independently derived expected result. Freeze oracle provenance (reference version, source URL, fixture generator, seed, digest). NIST StRD certified digits and analytic/rational/high-precision tests outrank implementation-to-itself agreement. Pin SciPy/R/Statsmodels comparison environments; not production dependencies.
2. Red/green: regression fails at parent (or missing capability cannot compile); pass exact head, with negative controls and mutation witnesses (ddof, covariance sign, variance-vs-std, one-sided/two-sided, seed replay, wrong axis/weights). Tests assert values, typed error reason, coverage or invariant, not mere existence. No tolerance widening to make failures pass. Tolerance is per case: exact integers/replay; derived ULP/absolute/relative error for floating-point, condition-aware bounds for ill-conditioned cases; statistical acceptance based on sampling error and preregistered confidence bands. No fixed universal tolerance. Validate failure atomicity and nonfinite/empty policies.
3. Perf: baseline and candidate on same hardware/compiler/features, warmup, repeated timings and uncertainty; throughput and peak/scratch memory for streaming, batch, covariance, quantiles, MC. Measure allocations with existing Mnemosyne harness; no additional per-observation allocation in streaming APIs; report regressions and explicitly justify trade-offs. GPU claims require device evidence.
4. Docs: API rustdoc with equations/units/assumptions/failure modes, executable hand-oracle examples, mdBook derivations and limitations, changelog with compatibility class, migration examples, supported/unsupported parity matrix, explicit distinction between standard uncertainty, standard error, coverage interval and bias. Review claims against source. No new API marked supported before its acceptance evidence.
5. Release: fmt, strict Clippy, no_std core, locked nextest, doctests, rustdoc, book examples, supply-chain/architecture/Atlas conformance, exact-head benchmark and CI. Validate x86_64/aarch64 Linux, macOS and Windows; replay contracts vs platform-dependent numerical tolerances. Clean external consumer and package dry run, exact archive digest and dependency graph, SemVer against published core; private adapters separately qualified. Beta freezes public scope, RC reruns exact artifact and consumers; only release after review/authority and no known incorrect exposed path.

## References

- BIPM/JCGM [GUM JCGM 100:2008](https://doi.org/10.59161/JCGM100-2008E), [Monte Carlo JCGM 101:2008](https://doi.org/10.59161/JCGM101-2008), [multiple outputs JCGM 102:2011](https://doi.org/10.59161/JCGM102-2011), [measurement models GUM-6](https://doi.org/10.59161/JCGMGUM-6-2020), [2026 nonlinearity amendment](https://doi.org/10.59161/PPDI3267).
- [NIST Statistical Reference Datasets](https://www.itl.nist.gov/div898/strd/general/howto.html), [SciPy statistical API](https://docs.scipy.org/doc/scipy/reference/stats.html), [Statsmodels documentation](https://www.statsmodels.org/stable/index.html), [R stats](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/00Index.html).
- [Atlas ADR 0026](https://github.com/ryancinsight/atlas/blob/main/docs/adr/0026-tyche-uq-promotion.md), [local release ADR](adr/0006-release-scope-1-0.md). Review source editions and example acceptance before claiming standards compliance.

## Named first-order reporting in `tyche_core::uncertainty::gum`

Use `Source` in Jacobian column order. Every name must be unique. A standard
uncertainty describes one input in its own units. An evaluation type records
how that uncertainty was obtained. Assign degrees separately. A certificate
can have finite degrees. An unknown value on an active input precludes
independent-source coverage.

The following choices are explicit assertions by the caller.

| Dependence | Evidence required | Marginal coverage |
|---|---|---|
| `Independent` | Independent inputs and independent variance estimates | Welch–Satterthwaite (G.2b) at fractional degrees |
| `JointSample` | Sample means, standard errors and correlations from the same complete independent jointly normal observations | One linear contrast with n−1 degrees |
| `Known` | Entire input covariance known, all degrees infinite | Normal limit |
| `Correlated` | Pairwise correlation matrix only | Covariance and signed attribution, no factor |

For `JointSample`, project each observation onto a fixed gradient. The
resulting n scalar observations have the propagated mean variance and n−1
residual degrees. A gradient estimated at the sample mean introduces the
usual linearization approximation. Check the local model and the normal
approximation, especially for ratios, bounded errors and nearly zero slopes.
With shared references, use independent underlying sources if justified.
Do not count a common calibration twice or square signed variance shares
in the Welch–Satterthwaite denominator.

Call `propagate` once for all rows. Request `budget` separately to inspect
named contributions. Standardization forms B = J diag(u) once and retains
each sign. Choose units so output variances are normal or exactly zero.
The covariance is B R Bᵀ. Each interval is marginal. Simultaneous vector
coverage requires a separate region calculation (JCGM 102). Reuse a
`Coverage` at other centers only while the Jacobian, input budget,
degrees and target probability remain unchanged.

The optional `aequitas` feature on `tyche-core` provides `gum::si`. Pair each
input with a derivative via `Effect::new` and combine effects of the same
output dimension. The hydrophone fixture uses pressure = voltage / sensitivity.
A positive voltage–sensitivity correlation reduces the output variance
because the two derivatives have opposite signs.

The five observations from JCGM 100:2008 Table H.2 give 0.2955816774 Ω
for the linearized reactance uncertainty in H.2.3, rounding to 0.296 Ω.
Table H.3 prints 0.295 Ω. Transforming each observation first (H.2.4)
gives 0.2954890856 Ω, rounding to the 0.295 Ω printed in Table H.4.
The regression tests both methods from the observations.

For repeated measurements, construct `Prepared::new(&sources, dependence)`
once. Its immutable borrows tie the validation to the original inputs.
Use `prepared.propagate(&jacobian)` for each new operating point. Every
new derivative and output is still checked. `prepared.shares(&gradient)`
uses linear storage and returns only the signed source contributions.
Use `prepared.budget(&gradient)` when individual cross terms are needed.
Independent budgets fill the diagonal directly. They require no identity
matrix and no factorization.

Use one caller-owned `FactorCache::default()` per stream or worker.
`combined.coverage_cached(probability, &mut cache)` reuses a dimensionless
factor only when both effective degrees and probability match exactly.
Every hit scales the current standard uncertainty. Failed inputs cannot
return a cached interval. Aequitas callers can use `si::coverage_cached`.
There is no allocator, global lock or thread-local state on this path.

For a sequence of rows where cross-output covariance is unnecessary,
iterate over `prepared.marginals(&rows)`. It uses a single-output kernel
specialized on scalar and input count regardless of batch length. Each
item is a separate result. Handle errors per row or stop at the first
failure. Empty input yields no items. The dense exact fallback still
requires quadratic scratch in the input count. Use the full report for
joint inference or any downstream calculation needing cross-covariances.

For alternating coverage levels, initialize
`let mut factors: [FactorCache; 2] = Default::default();` and call
`combined.coverage_cached_in(p, &mut factors)` or its Aequitas equivalent
`si::coverage_cached_in(combined, p, &mut factors)`. Choose a small capacity
at compile time. Hits only read slots. When full, a new key replaces the
earliest insertion. Capacity zero performs an uncached calculation.
Lookup and insertion are linear in capacity. If every key is different,
use `coverage` directly. When only the central estimate changes, retain
the existing coverage and call `interval` with the new estimate.
