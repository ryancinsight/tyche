# Tyche path to 1.0.0 (patch-level roadmap)

Audit date: 2026-12-21. Basis: `main` at `4083400` (#235). This document is the
executable plan; [ADR 0006](adr/0006-release-scope-1-0.md) keeps the release
scope, [statistics-uq-v1](statistics-uq-v1.md) keeps the estimator contracts and
acceptance fixtures, [milestones](../backlog/milestones.md) keeps the named exit
checks and [checklist](checklist.md) keeps the release gates. Where the version
numbers here differ from those documents, this file wins and they are updated
in the same change as the release they describe.

## Versioning rule used by this plan

- Additive, compatible work ships in a patch (`0.x.y+1`): new estimators, new
  types and new methods, correctness repairs that keep the public signature and
  replay vectors, documentation and qualified optimizations.
- A breaking change ships in a pre-1.0 minor (`0.x+1.0`), and every consumer is
  moved in the same train. Breaking changes are collected and shipped once,
  in 0.9.0, so consumers migrate once (0.8.0 was spent on the Eunomia 0.14
  dependency line, #284).
- A correctness bug whose real fix needs a different signature is fixed in a
  patch with a new, correct API beside the old one; the old one is deprecated
  by 0.8.7 and removed in 0.9.0.
- Every minor is followed by at least one patch (consumer migration and
  qualification). No version is skipped silently and none is yanked: breakage
  is fixed forward.
- Dependencies move to their newest published versions. A move of a normal
  dependency to a new pre-1.0 line is a minor for the crate that carries it
  (Atlas version guard, Atlas #984).
- A merged manifest version bump on `main` publishes itself
  (`.github/workflows/rust-release.yml`, Atlas ADR 0068). 1.0.0 pre-releases
  and 1.0.0 itself are published only after the owner's explicit approval.

## Readiness audit (state at the basis)

### Packages

| Package | Workspace | crates.io | Publish | Runtime dependencies |
| --- | --- | --- | --- | --- |
| `tyche-core` | 0.7.4 | 0.7.4 | yes | `eunomia` 0.13 (no_std + alloc) |
| `tyche-moirai` | 0.5.0 | 0.2.0 | `publish = false` | `moirai-core`/`-executor` 0.12 (git) |
| `tyche-consus` | 0.5.0 | 0.2.0 | `publish = false` | `consus-*` 0.5/0.6 (git) |
| `tyche-uncertainty` (facade, lib `tyche`) | 0.5.0 | 0.2.0 | `publish = false` | the three above |

The `tyche` name on crates.io belongs to another project; the facade publishes
as `tyche-uncertainty`. The registry copies of the adapters and facade (0.2.0)
are three minors behind the workspace.

Newest published providers at the basis: `eunomia` 0.13.6, `moirai-core` and
`moirai-executor` 0.13.0, `mnemosyne-memory` 0.12.0, `consus-core` 0.5.0,
`consus-zarr` 0.6.0, `consus-compression` 0.5.0, `proptest` 1.12.0,
`criterion` 0.8.2. The workspace requires `eunomia` 0.13.0, Moirai 0.12,
Mnemosyne 0.11 and `proptest` 1.11.

### Milestone exits

| Milestone | Named exit | State |
| --- | --- | --- |
| M-statistics | `statistics_reference::certified_moments_and_covariance` + example | exit present on `main`; standing gates open (#209, open bugs below) |
| M-study-schema | `study_schema_roundtrip_and_corruption` + `study_schema` example | present on `main` |
| M-study-schema | `resampling_reference::enumerated_bootstrap_interval` + example | present from 0.7.8 |
| M-propagation | `propagation_reference::correlated_joint_output_covariance` | present from 0.7.10 |
| M-nonlinear | `monte_carlo_reference::nonlinear_normal_square_moments` | present (0.7.12) |
| M-inference | `inference_reference::certified_regression_and_anova` | absent |
| M-consumer-closure | `consumer_reference::kwavers_bootstrap_and_covariance_contract` + `consumer_reference` example (M-consumer-closure) | absent |
| M-1.0 | `independent_reader_rejects_inconsistent_archive` + `study_reader` example | test and example present |

So 0.7.x shipped the archive half of M-study-schema plus quantiles, histograms
and information estimators, but not the resampling intervals.

### Open correctness items

| Issue | Defect | Fix class |
| --- | --- | --- |
| #224 | type-7 `linear_quantile` rounds the endpoint sum before the exact weight, losing or flipping near-zero results | patch |
| #216 | `Covariance::pearson` returns `Unrepresentable` for exactly linear data rounding to 1 + 1 ulp; `CorrelationScreening` clamps the same quantity | patch |
| #218 | `map_unit` / LHS can return the documented-exclusive upper bound (f32 often, f64 rarely) | patch if every frozen replay vector is unchanged, otherwise 0.9.0 |
| #215 | Morris elementary effects ignore step direction (magnitude-only input) | patch: signed-step API added, magnitude API deprecated; removal in 0.9.0 |
| #217 | `ConformalCalibrator` caps rank `k > n` at the largest score (under-covers); f32 rank rounding | patch: exact integer rank and an explicit unbounded result added, old method deprecated; removal in 0.9.0 |
| #231 | hard-information throughput for the RITK consumer | 0.7.3 and 0.7.4 shipped the specialization; needs the consumer re-measurement to close |

### Owner-held items

- #236 is closed: the owner chose the newest published Moirai 0.13 and
  Mnemosyne 0.12 (#242). The 0.8.0 row moves to their next lines.
- #209 and #211: installed-state receipts and the isolated correlation
  benchmark need the registered Atlas workstation and a clean checkout.
- ADR 0007 acceptance (`TYCHE-ADR-0007-ACCEPT`) needs the owner's confirmation.
- Drafts #208 (0.7.0 integration: intervals, structured study metadata) and
  #214 (first-order propagation) were carried forward into 0.7.8, 0.7.9 and
  0.7.10 and closed as superseded once that work merged.

### Monomorphization and duplication

- `linear_quantile_with<P: LinearQuantileProbability>` (sealed) is already the
  one implementation; `linear_quantile` and the type-suffixed
  `linear_quantile_f64` on `SortedSample` and `SelectionSample` are one-line
  forwarders kept for 0.7.0 compatibility. 0.7.5 deprecates
  `linear_quantile_f64` in favour of `linear_quantile_with`; 0.9.0 removes it.
- The compensated (Kahan) step is written twice: generic `add_compensated`
  (`statistics/shape.rs`) and binary64-only `compensated_add`
  (`statistics/information.rs`). 0.7.5 makes the second call the first; the
  root fix is a compensated-sum primitive in Eunomia beside eunomia #316,
  which Tyche then adopts.
- No `dyn` dispatch exists outside `Error::source`. The one- and two-channel
  histogram kernels are deliberate specializations of the N-channel kernel and
  stay.
- eunomia #316 (provider-owned sum-of-products accumulation) and eunomia #326
  (shared `assert_close`) are the root fixes for Tyche's propagation
  contractions and test helpers; Tyche adopts them, never copies them.

### Atlas position

- Atlas ADR 0026 makes Tyche the stack's domain-neutral statistics, probability,
  inference and uncertainty-propagation provider; ADR 0077 and consolidation
  decision 11 assign Tyche nothing new.
- Atlas wave 0 moves every member to one provider line (Moirai, Aequitas 0.12,
  Eunomia 0.13.6). Atlas's critical features for Tyche are
  `seeded-stream-and-state` and `study-persistence-and-scheduling` (handoff
  F22; incoming F01, F04, F11).
- Consumers sit on three Tyche lines: Kwavers and CFDrs on 0.6, Helios on
  0.7.0, RITK on 0.7.4. Atlas does not yet record RITK as a consumer.
- Atlas `backlog/atlas-pub-010.md`: Tyche still carries an inline copy of the
  shared release workflow.

## Adapter and facade versions

`tyche-moirai`, `tyche-consus` and `tyche-uncertainty` keep their own line
(workspace 0.5.0) until 0.9.3:

- A provider move inside a 0.7.x core patch that changes an adapter's normal
  dependency line (for example #236's Moirai move) bumps that adapter, and the
  facade, to 0.6.0 in the same release. The adapters are `publish = false`
  until 0.9.3, so nothing reaches crates.io.
- 0.9.0 bumps them again only if it moves a dependency line again or breaks
  their API.
- 0.9.3 aligns all four packages on the core's line and publishes the adapters
  and facade. On crates.io they jump from 0.2.0 to 0.9.3; the CHANGELOG lists
  the unpublished lines from 0.3 through the last one so the gap is explicit.

## Release train

Each row is one release. The PRs inside a row merge in order; the last one
bumps the version. Exit checks are the named tests and examples in
[milestones](../backlog/milestones.md).

### 0.7.x — compatible repairs and additive capability

| Release | Contents | Exit |
| --- | --- | --- |
| 0.7.5 | Fix #224 at the root: Eunomia 0.13.7 exposes its correctly rounded two-product sum (`RealElement::fused_product_sum`, eunomia #363) and type-7 interpolation uses it. Fix #216 by clamping a finite rounded Pearson correlation to `±1` (the accumulated sums carry `n`-dependent roundoff, so no fixed bound separates roundoff from corruption; NumPy `corrcoef` and `CorrelationScreening` clamp the same way). Deprecate `linear_quantile_f64` in favour of the existing sealed-generic `linear_quantile_with`; share one compensated-sum step. Backfill CHANGELOG for 0.7.3 and 0.7.4. Ships the merged Morris `sigma` correction (#219). Moirai/Mnemosyne line follows the owner's #236 answer. | regressions red on 0.7.4, green on head; exact-rational and NumPy fixtures |
| 0.7.6 | #218 exclusive upper bound: `Parameter::map_unit` returns the largest value below `upper` instead of `upper`, on Eunomia 0.13.8's new `RealField::next_down` (eunomia #365), and Latin hypercube unit coordinates stay below one; in-range and frozen replay values are unchanged. #215 signed Morris steps (`ElementaryEffects::from_signed_steps*`; the uniform-`delta` constructors are documented as the positive special case). #217 exact conformal rank and `ConformalQuantile::Unbounded` (`quantile_in_place`, `quantile_sorted`); the capped `calibrate_*` forms are documented as superseded, with removal in 0.8.0. | regressions red on 0.7.5, green on head; replay vectors unchanged |
| 0.7.7 | RNG helpers that RITK needs to drop `rand` (ritk #220 / tyche #220): bounded integer draw, permutation and sampling without replacement on versioned counter streams, with frozen replay vectors. | exact known-answer vectors; uniformity laws |
| 0.7.8 | Bootstrap intervals from #208: percentile and basic intervals, paired rows, moving-block design. | `resampling_reference::enumerated_bootstrap_interval` + `resampling_reference` example (closes M-study-schema) |
| 0.7.9 | BCa (all scalar types; AS 241 normal quantile) and stratified resampling from #208. Structured study metadata and the `study_reader` example from #208 follow as an adapter-only change (`tyche-consus`, no core release). | `bca_reference` + `resampling_reference`; M-1.0 reader exit runnable once the adapter change lands |
| 0.7.10 | Shipped (#247). First-order propagation from #214 on Eunomia's correctly rounded `fused_dot` (eunomia #316, 0.13.9/0.13.10): correctly rounded dense `J C Jᵀ` with shifted-Cholesky PSD validation and rank (rank-deficient allowed), the factor form `(J L)(J L)ᵀ`, and signed variance budgets. | `propagation_reference::correlated_joint_output_covariance` + `propagation_reference` example (M-propagation) |
| 0.7.11 | Shipped (#249). Dense propagation on Eunomia 0.13.11's `compensated_dot` (eunomia #369): a certified two-stage contraction with the exact path as fallback and an `O(n)` structural-zero check, `O(m n² + m² n)`; same values and refusals as 0.7.10, structural zeros now `+0`. | `propagation_reference` (adds midpoint, overflow-guard and structural-zero tests); module test that certified entries equal the exact path |
| 0.7.12 | Shipped (#251). Joint Monte Carlo propagation: correlated Gaussian through a caller-supplied factor, batch Monte Carlo standard errors (JCGM 101 §7.9), fixed or adaptive stopping with its reason, first-order comparison scored in standard errors; `Covariance` updates up to 2.9× faster. | `monte_carlo_reference::nonlinear_normal_square_moments` + `monte_carlo_reference` example (M-nonlinear) |
| 0.7.13 | Shipped (#255). Fractional-mass Shannon entropy `statistics::information::shannon_entropy` for RITK #1699, compensated, no scratch allocation. | `information` unit tests; archive and registry consumer qualification |
| 0.7.14 | Shipped (#256). Distribution functions (normal, uniform, Bernoulli/binomial, Poisson, exponential, gamma, beta, Student-t, chi-square, F): density, log-density, distribution and survival functions and their inverses on Eunomia 0.13.13's special functions (the densities, `erfcx` and `erfc_inv` added there first, eunomia #372); standardized arguments as double words with a first-order correction; BCa's normal functions move onto the same kernels. | `distribution_reference` against mpmath references at exact binary64 inputs (SciPy 1.18.1 cross-check pinned in the generator) + `distribution_reference` example |
| 0.7.15 | Shipped (#275). Replay-safe, allocation-free bulk sample streams (scalar, paired and discrete cursors), opt-in Ziggurat Normal and Exponential, inverse Uniform and Exponential, Marsaglia–Tsang Gamma, Beta, Student t and chi-square sampling; version 2 stream coordinates unchanged (#269, #274). | replay digests, allocation and paired-timing checks on Linux, macOS and Windows |
| 0.7.16 | Shipped (#277). Optional `hermes` feature: `HermesSampler` allocation-free normal, paired normal and exponential fills on crates.io Hermes 0.12.1, in Core's existing counter domains. | replay and paired-stream qualification |
| 0.7.17 | Shipped (#279). No-std, stack-allocated `ConstantVelocityKalman<T, D>` with one validated Joseph correction shared across synchronous tracks (#278). | `tyche-core` unit tests and release-candidate qualification |
| 0.7.18 | Shipped (#282). Eunomia 0.13.18, whose public error-free transformations and `DoubleWord` close eunomia #346. | locked workspace check |

### 0.8.x — the Eunomia 0.14 line, then additive patches

| Release | Contents | Exit |
| --- | --- | --- |
| 0.8.0 | Shipped (#284). Dependency lines only: Eunomia 0.14.1 (`bytemuck` gated, `default_epsilon` removed upstream), `hermes-simd` 0.13.0, Aequitas 0.14.4. No Tyche API was removed, so the superseded 0.7.x APIs move to 0.9.0. | locked workspace check, package check |
| 0.8.1 | Shipped (#286). `distribution::kernel` takes its two-sum and two-product from `eunomia::eft` instead of private copies, keeping its guard that an overflowed sum or product carries a zero low word (#280). | existing kernel unit tests; locked workspace tests |
| 0.8.2 | Shipped (#290). Typed motion, noise, elapsed-time and covariance roles for `ConstantVelocityKalman` behind the optional `aequitas` feature (#285), for Kwavers and Theia. | feature and scalar builds, compile-failure doctests, no-default build in hosted CI |
| 0.8.3 | Shipped (#291). Named GUM uncertainty budgets, effective degrees of freedom and marginal coverage under explicit dependence assumptions, with reusable `Prepared` validation and `FactorCache` quantiles (#289). | budget and coverage tests; optional `aequitas` dimension checks |
| 0.8.4 | Shipped (#292). GUM budget performance: symmetric variance terms once, inactive shares skipped, streamed marginals, allocation-free cached coverage factors. | same-runner comparison against registry 0.8.3 |
| 0.8.5 | Distribution kernels at the root, after 0.8.1 took the error-free transformations: the double-word arithmetic moves onto Eunomia's `DoubleWord` (with `RealField`, eunomia 0.14.1); the next Eunomia patch adds its exponent-carried product (eunomia #373) and scaled (mantissa and exponent) gamma and beta densities, and Tyche drops its own copies in `distribution::kernel` (double-word `ln`/`exp`, the small-shape `ln Gamma`) for them. Densities whose gamma or beta density alone is subnormal or overflows (a gamma scale far from 1, an `F` far into a tail) then keep full accuracy (0.7.14 takes those through a single-word logarithm, off by up to about `|ln f| 2^-53` relative); the `F` tails with a subnormal beta argument take `ln(a B(a, b))` as a double word (0.7.14 sums two single-word logarithms: up to 56 ulps in the tail, and a complement that carries that absolute error, so it loses relative accuracy as it falls where a degree of freedom is small); Eunomia's incomplete gamma and beta functions and densities take double-word arguments, which lifts 0.7.14's `2^46` bound on gamma shapes (scale not a power of two) and `F` degrees of freedom; the corrected tails call one Eunomia function for the value and its density. | `distribution_reference` bounds tighten; no Tyche-local double-word code left |
| 0.8.6 | Inference and regression: t tests (Welch and pooled), proportion, chi-square, one-way ANOVA, rank tests, Holm/BH; OLS/WLS on a caller-supplied QR. | `inference_reference::certified_regression_and_anova` + `inference_reference` example (M-inference) |
| 0.8.7 | `#[deprecated]` on everything superseded in 0.7.x (`linear_quantile_f64`, the capped `ConformalCalibrator::calibrate_*`), so 0.9.0 removes only what has carried the attribute for one release. | `cargo-semver-checks` minor report |

### 0.9.x — the breaking cleanup, then consolidation

| Release | Contents | Exit |
| --- | --- | --- |
| 0.9.0 | Remove everything deprecated in 0.8.7 (`linear_quantile_f64`, the capped `ConformalCalibrator::calibrate_*`). #218 if it changed a replay vector. Move adapters to the Atlas wave-0 Moirai line if 0.7.5 did not already reach it. Final public API review: `#[non_exhaustive]` on errors and reports, sealed extension traits, consistent names. Every consumer PR (RITK, Kwavers, CFDrs, Helios) opened in the same train. | `cargo-semver-checks` major report matches the change list |
| 0.9.1 | Consumer migration lands: all four consumers on 0.9; gaps found are fixed in Tyche. | consumers' own suites green on 0.9.1 |
| 0.9.2 | Atlas statistics inventory (M-consumer-closure): migrate duplicated estimators out of consumers (Kwavers bootstrap and covariance, CFDrs statistics, RITK estimators and RNG), record RITK in Atlas. | `consumer_reference::kwavers_bootstrap_and_covariance_contract` + `consumer_reference` example (M-consumer-closure) |
| 0.9.3 | Release engineering: call Atlas's shared release workflow (atlas-pub-010), make the adapters and facade publishable from crates.io dependencies and publish them at the core's line, platform matrix (x86_64/aarch64 Linux, macOS, Windows), the isolated correlation benchmark and installed-state receipts that close #209, the owner's finish-or-retire decision that resolves #211's held checkout, ADR 0007 acceptance, mdBook and rustdoc completeness. | fresh external consumer installs all four packages |
| 0.9.4 | Repairs found by 0.9.3 qualification, if any. | full standing gates |

### 1.0.0

| Release | Contents | Gate |
| --- | --- | --- |
| 1.0.0-beta.1 | Scope freeze: documented surface, unit/shape/error/replay contracts, supported package graph. | #209 and #211 closed; owner approval to publish |
| 1.0.0-rc.1 | Re-run every gate on the exact archived artifacts and clean consumers; rc.2 only if repaired. | owner approval to publish |
| 1.0.0 | Stable release. | owner approval to publish |

## Per-release gates

Every release in the train passes, on its exact head: `cargo fmt --all -- --check`,
`cargo clippy --workspace --locked --all-targets --all-features -- -D warnings`,
`cargo test --workspace --locked --all-features` (doctests included), no_std
check of `tyche-core`, `cargo doc` with warnings denied, the release workflow's
mutation and SemVer gates, and the package check. Before merging, a separate
reviewer checks overlap with other open PRs and monomorphization opportunities.
Performance-sensitive changes carry a comparison against the published
predecessor on the same runner.
