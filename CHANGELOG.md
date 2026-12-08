# Changelog

- [verification] Integrate the qualified main test-module split, relocated release checklist and explicit Rust 1.95 registry/replay verification into the 0.7.0 draft. New exact-head verification pending; no production arithmetic or version change.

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

## Unreleased

- [verification] 2026-12-08: #214 predecessor `a1f638b` [native verify](https://github.com/ryancinsight/tyche/actions/runs/48085718080/job/147545525300) passed 172/172 and cross-covariance mutation; aggregate draft-only rejection. Hosted dense/factor medians 372559/7214354 ns per 131072 queries compare different input representations and validation, not an equivalent-kernel speedup. Interim typed LostSummand refusal prevents the exact 2^p,1,-2^p variance-erasure witness; conservative false refusals and partial rounding remain. Provider accumulation tracked by [Eunomia #316](https://github.com/ryancinsight/eunomia/issues/316); no milestone closure, new native mutation/timing pending.
- 2026-12-08: #214 head `54f7440` failed [native Clippy](https://github.com/ryancinsight/tyche/actions/runs/48099179440/job/147593477259) and three consumer/reference lanes at E0599 (concrete F32/F64 `from_f64` lookup in the new test). `2d322da` uses the already-established generic `RealField` conversion and checks all six input permutations on all four scalar types. Independent rational and explicitly rounded binary32/binary64 oracle: exact variance 1 for every order; two orders refuse, four yield 1 in the interim contract. No production changes or new timing claim; native red/green and Eunomia #316 remain open. 0.7 candidate unchanged.
- 2026-12-08: exact head `596ba3f934ed` [native verify](https://github.com/ryancinsight/tyche/actions/runs/48109154196/job/147629073361) passed 173/173 tests, 22 doctests, both production mutations and four restored propagation tests; aggregate rejects draft status. Hosted dense/checked medians 492258/15222379 ns per 131072 queries are not matched kernels. Add a benchmark-only unchecked factor lane with the same inputs, loop structure and mirrored output, balanced three-lane rotation, and exact integer equality. New native timings pending. Independent product-rounding witness with e = 2^(1-p): ((1+e)(1-e)-1)^2 = e^4 (2^-92 binary32, 2^-208 binary64), but current multiplication rounds to 1 and the absorption guard cannot detect the lost residual. Provider repair remains open in Eunomia #316; no release gate closed.

- [patch] Avoid intermediate rounding in basic bootstrap confidence interval reflection when doubling the original statistic is finite. Preserve overflow recovery, rank convention and allocation-free contract. Four-scalar exact dyadic and actual predecessor qualification pending.

- 2026-12-08: [Independent Aequitas registry receipt](https://github.com/ryancinsight/tyche/actions/runs/48019506151/job/147316785143) passed on Rust 1.95 at Tyche `2d40378c58ad59e9f3b8826349d572d61205de97`: archive SHA-256 `d70dc07daa0d27fa6aa709f826feb72668918ed5e037ff52357b721d65249c4d`, clean archived revision `cffa7e7d53f31d6293946ced8e211c99cdf38dfd`, affine/non-SI/CT fixture and malformed-wire rejection passed; published 0.7.0 predecessor failed with E0599 for decode. Exact-head [native](https://github.com/ryancinsight/tyche/actions/runs/48019506777/job/147316785947) 168/168 nextest and 22 doctests, [package/SemVer](https://github.com/ryancinsight/tyche/actions/runs/48019506741) and [three-host schema](https://github.com/ryancinsight/tyche/actions/runs/48019506154) passed; aggregate rejected draft only. Migration `810d7d1` pins private Consus adapter to exact registry 0.8.0, uses verified archive checksum in workspace lock, checks isolated/workspace package identity, preserves both historical provider revisions under explicit matching expectations. Wire size and Core production code unchanged. New locked native/schema/mutation qualification pending; standing installed-state, isolated timing, ADR and consumer gates remain open.

- 2026-12-08: Aequitas #239 merged as `cffa7e7d53f31d6293946ced8e211c99cdf38dfd`. The first [publish attempt](https://github.com/ryancinsight/aequitas/actions/runs/48003639781/job/147265094910) returned HTTP 500 after upload; [retry](https://github.com/ryancinsight/aequitas/actions/runs/48003639781/job/147315639518) confirmed the planned 0.8.0 version already exists on crates.io, and tag points to the merge. Add isolated exact-version registry probe at Rust 1.95: independent 55-byte temperature interval, affine/non-SI/CT semantics, malformed version and negative-zero rejection, archive checksum versus lock, archived clean source SHA, and actual 0.7.0 predecessor missing decode. Native receipt pending; keep existing Git pin until the registry source is verified. No new production API or Tyche version change.

- [verification] Exact candidate b20c916 passed independent archive IID mean standard error at Rust 1.95 and the default toolchain; 168 native tests, 22 doctests. Reconciled upstream Aequitas coordinate draft with current main, awaiting provider CI. No production arithmetic, pin, version or release change.

- [verification] Qualify IID mean standard error on exact candidate 9c8a626: 168 native tests, 22 doctests, predecessor and production count mutation rejected, restored pass. Add a shifted analytic IID witness to the independent archive/registry consumer; fresh consumer execution pending. No version change.

- [minor] Explicit IID arithmetic-mean standard error via checked sample moments and count. Independent analytic reference, predecessor/count mutation and native query timing pending. Prior physical schema and supply-chain exact-head checks passed; no release or standing-gate closure.

- [verification] Correct the private Aequitas dependency's implicit wildcard by
  requiring its exact 0.6.0 version at the already pinned revision; retain
  cargo-deny policy. Add exact physical archive budget and revision/preflight
  mutation witnesses. New native qualification pending; no package version
  change.

- [minor] The private Consus adapter binds ordered input and response columns
  to versioned Aequitas descriptors and records the exact provider revision.
  Structured replay validates the schema before reading either array.

- [verification] Extend the isolated release/archive consumer to cover paired replay, moving blocks, stratified last-address replay and the independent enumerated nonzero BCa oracle; prior exact-head structured recovery benchmark passed. Candidate requalification pending; no version change.

- [minor] Private Consus adapter: opt-in statistical archive recovery validates metadata before numeric payload requests, preserving the opaque reader and declared byte budget. Independent predecessor and bypass mutation passed at 980f02d; add exact provider-returned byte and comparative recovery timing qualification. New measurements pending; no package version change.

- [minor] Private Consus adapter: compose borrowed provenance, covariance and marginal sections in a strict versioned statistical envelope; validate before structured archive writes. Unit identity and final schema acceptance remain pending. Three-platform native envelope qualification passed at 80c0121; benchmark buffers now allocated once outside timing to respect stack limits. Exact integrated release head remains unqualified.

- [minor] Private Consus adapter: versioned packed covariance metadata with explicit interpretation, width, finite and nonnegative-diagonal validation; native qualification pending. No PSD, unit-conversion or full schema claim.

- [minor] Private Consus adapter: add borrowed versioned study provenance codec for model, estimator and input-source identities/revisions, strict framing and exact buffer validation (three-platform native qualification and Linux predecessor/framing mutation passed at `9abde34`; units, distributions and covariance remain separate).
- [security/verification] #212 merged the serde_json 1.0.157 private/dev lock correction for RUSTSEC-2026-0649 and -0650 and eight-case correlation benchmark CI smoke. The 0.6.0 maintenance head passed cargo-deny; repeat on the integrated 0.7.0 candidate. No published package or isolated timing claim.

- [minor] Add binary64 BCa interval with midrank ties, shared jackknife shape, exact rational ranks for zero adjustment and explicit degenerate-adjustment rejection (qualification pending).
- [verification/performance] Exhaust finite Bernoulli BCa coverage and refusals; terminate converged normal inversion without changing predecessor bits (native qualification pending).

- [verification] Add independent seeded finite-bootstrap percentile/basic coverage and reflected-endpoint mutation witnesses (native qualification pending).

- [minor] Add count-preserving stratified bootstrap over borrowed positive stratum sizes, using global draw ordinals and the existing bounded sampler. (0.7.0 integration candidate; publication pending)

- [minor] Add fixed-length non-circular moving-block bootstrap index fills, sharing the existing bootstrap counter, with explicit replay parameters and transactional shape validation. Independent reference and mutation qualification pending.

- [minor] Equal-tail percentile/basic bootstrap confidence intervals using exact rational empirical ranks.
- [minor] Versioned binary64 study archive with manifest-last logical completeness and Consus checksums; interrupted-write and independent filesystem recovery witnesses.
- [minor] Optional declared aggregate study payload budget checked before payload requests; no claim of bounded provider allocation.

## 0.6.0 (published 2026-12-07 UTC)

- [release] Verified registry artifact and exact published revision in the release checklist; private adapter distribution unchanged. Outstanding Atlas acceptance is not a release claim.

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

0.7 integration qualification follow-up: correct the strict Clippy failure in [native CI](https://github.com/ryancinsight/tyche/actions/runs/47741742556/job/146374253888) by traversing the prevalidated inclusive counter range directly (no conversion expect); cover the final u64 address and add exact two-observation Bernoulli coverage witnesses (6/16 vs 0/16 at p=1/4, reversed at p=3/4). Native qualification pending; no general coverage, performance or release claim. The 0.6 candidate remains unchanged.


- Covariance qualification repair: exact head `e5c9e05` passed the Windows/macOS schema jobs and Linux unmutated tests, but strict formatting failed and the Linux negative-diagonal mutant reused the predecessor's build artifacts (unresolved imports, not a scientific red result). Apply rustfmt's exact reported changes and isolate red/mutant Cargo target directories for all three schema mutation lanes. Requalification pending; do not count the failed mutant as a pass.


### 0.7 marginal wire increment (candidate)

`TYCHDIST` records one marginal descriptor per input column, version u32 and width u64 little endian, then fixed 20-byte entries (u32 tag, two binary64 parameters). Tags: 0 unspecified (both parameters +0), 1 fixed point (second parameter +0), 2 continuous uniform (lower < upper), 3 normal (mean, strictly positive standard deviation). All parameters finite. This is a bounded metadata subset, not a sampler, distribution-fit assertion, joint distribution or an independence assumption. Unspecified is explicit; experimental bounds alone do not imply a uniform law. Coordinates are recorded without unit conversion; standard deviations are interval quantities. Unsupported distributions and Aequitas-aware unit/envelope qualification remain open. Independent 100-byte Python struct fixture, invalid scale/order/framing tests, Consus recovery, three-platform native workflow and Linux predecessor/zero-scale mutant plus fixed-storage timing example are supplied; native results pending. At width 64 the wire is exactly 1300 B including header, versus 20 B per descriptor. No timing gain or isolated benchmark claim.


- Covariance qualification receipt: `0ef82c578b7f4bef111059140b2ef0cc341ea660` passed [three-platform schema qualification](https://github.com/ryancinsight/tyche/actions/runs/47820932827), [Linux red/mutation/restored and timing](https://github.com/ryancinsight/tyche/actions/runs/47820932827/job/146634939013) and [strict native verify](https://github.com/ryancinsight/tyche/actions/runs/47820933502/job/146634942005) (157/157 nextest, 22 doctests total). Negative-diagonal mutation now fails at the assertion, not compilation, and all three restored covariance tests pass. Width 64, 2080 entries, 16664 B wire vs 32768 B dense payload; 4096 round trips median 19.117418 ms (min 19.084006, max 19.301369 ms, nine hosted measurements; no comparative speed claim). Aggregate refuses draft as designed. Marginals candidate `e47b816` failed formatting; apply exact logged rustfmt differences. New head needs qualification, no milestone closure.


- Marginal wire qualification: exact candidate `e47b816aa67a68b79d4df1c25322c6386ab48c99` passed [three-platform schema](https://github.com/ryancinsight/tyche/actions/runs/47821391609), [Linux predecessor, zero-scale mutation, restored 3/3 tests and benchmark](https://github.com/ryancinsight/tyche/actions/runs/47821391609/job/146636527580). 64 descriptors, 1300 B wire, 1536 B source descriptors, 16 B borrowed view; 4096 round trips median 1.063080 ms, min 1.048788 ms, max 1.083399 ms (nine hosted samples). No isolated or comparative throughput claim. `393ccee` passed fmt and no_std but strict Clippy flagged possible panics in public decode; replace both fixed-header expectations with typed errors, not lint exemptions. Final combined head still needs qualification.

### Aequitas 0.7.0 candidate handoff (2026-12-07)

- Provider `683607de667a7b1becc76829ba91a49d29bce311` passed [455 native tests](https://github.com/ryancinsight/aequitas/actions/runs/47971565626/job/147158660618), [blocking registry SemVer](https://github.com/ryancinsight/aequitas/actions/runs/47971565722/job/147159123618) against 0.6.0/0.2.0/0.4.0 and a [clean locked Core archive consumer](https://github.com/ryancinsight/aequitas/actions/runs/47971565722/job/147159123350) on Rust 1.95 (archive SHA-256 `725136902884270349d1189542c2c22eb30ce6592a17d5a958c7d75e7e5e9435`). Core production source and dependency requirements are unchanged from the prior Tyche provider pin; the release version and source identity changed. Draft Tyche #208 now rehearses the exact provider candidate in the private Consus adapter, not a published registry package. An independent archive fixture rejects the previous provider revision under the new expectation and accepts it only with an explicit matching historical expectation; this is not an automatic migration or arbitrary descriptor lookup. Native locked integration and mutation qualification pending. Provider review-budget acceptance, publication and registry receipt, final provider repin, product handoffs, installed-state, isolated benchmark and ADR acceptance remain open. No version increment for Tyche, no gate waiver.

- [0.8.0 staged only] Add fixed-width checked first-order covariance contraction for a caller-supplied rectangular factor. Independent integer and signed shared-source fixtures; native verification, unit-aware integration, dense PSD and range/performance qualification pending. Not part of the frozen 0.7.0 release; no version bump.
