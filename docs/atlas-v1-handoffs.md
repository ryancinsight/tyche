# tyche Atlas v1 release handoffs

Atlas audited [`bd2354c2`](https://github.com/ryancinsight/tyche/commit/bd2354c2bea04b6421b2a4ab734413bacbe6fba7) on 2026-12-02. Default [`7d0c3370`](https://github.com/ryancinsight/tyche/commit/7d0c3370e7cb3b847b5fe7bd84f73cb483364813) is a separate candidate (Merge pull request #159 from ryancinsight/test/tyche-correlation-range-002-evidence). Compare its manifest changes before moving Atlas. Start with **Core 0.5.x → 0.6.x; private integrations separately** and choose exact package candidate numbers through the local release plan.

[Atlas provider and consumer contracts](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/README.md#provider-changes-and-consumer-acceptance) · [Atlas patch sprint checklist](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md) · [Full crate dependency inventory](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/dependencies.tsv)

[Expanded statistics/UQ release ladder](statistics-uq-v1.md) · [Tyche release checklist](checklist.md)

## Dependency backlog

- Incoming gates **F01, F04, F11**. Inspect the actual dependency version, source and activated feature before changing a product path.
- Outgoing gates **F22**. Replay seeded Helios/Kwavers/CFDrs cases plus Moirai scheduling and Consus restart. Qualify public Core independently of private storage and runtime adapters.

- Expanded consumer handoff: inventory every Atlas member and migrate generic statistics/uncertainty to Tyche only after provider acceptance. Keep domain models and device/array ownership local. See TYCHE-ATLAS-001; record exact consumer lock, source, features, typed fixture and performance evidence. These are planning targets, not completed handoffs.

## Release checklist

- [ ] Select the next local patch or an existing artifact for evidence-only work. Record the source, resolved crate graph and acceptance target for seeded state, correlations and durable study workflow.
- [ ] Close the required incoming gates for the selected crate and run the normal product path. Record native target/device, independent oracle and clean consumer evidence where required.
- [ ] Close the named outgoing handoffs. Record the reviewed artifact or Git revision, consumer lock, enabled feature and acceptance output. Repeat when a dependency or support claim changes.
- [ ] Close the next local minor gate with the compatible provider adoption and publish rehearsal where applicable. Record an individual row for each additional patch sprint and use the local release ledger for the package version.
- [ ] At beta freeze the supported crate, file, binding or application contracts. At RC rerun required consumer and platform paths against the exact release artifacts. Promote the stable line when its local and Atlas handoff exits pass.

## Atlas sprint checkpoints

Use these integration sprint numbers when recording cross-repo evidence. Add the actual local package version, exact revision and target in the same record. The member’s release ladder determines which local patch or minor carries each change.

| Atlas sprint | Deliverable or consumer proof |
| --- | --- |
| [v0.1.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v01x--establish-the-scope-exact-baseline-and-owners) | Check Atlas pin vs local release branch and record any source or manifest drift. |
| [v0.2.1](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v02x--freeze-the-first-provider-contracts) | Qualify Eunomia subnormal integer powers and scalar layout at the Rust floor (F01). |
| [v0.4.0](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Select the Moirai runtime/parallel/sync and host/transport cohorts (F04/F05). |
| [v0.4.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Verify Consus archive filter order, format tolerance and malformed-input handling (F11). |
| [v0.4.7](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Rehearse Tyche stream and retained-state replay through scheduler and persistence (F22). |
| [v0.7.1](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v07x--qualify-cross-product-interoperability-and-distribution) | Dry-run the exact publishable package closure or rebuild the declared Git source from an external checkout. |
| [v0.9.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Compare the supported public API and file compatibility against the local release baseline. |
| [v0.9.4](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Install the declared artifacts independently and retain consumer feature, version and source evidence. |

## Crates at the audited pin

| Package | Version | Publication setting | Local required dependencies |
| --- | --- | --- | --- |
| [`tyche-consus`](https://github.com/ryancinsight/tyche/blob/bd2354c2bea04b6421b2a4ab734413bacbe6fba7/crates/tyche-consus/Cargo.toml) | 0.4.0 | publish=false | `tyche-core` |
| [`tyche-core`](https://github.com/ryancinsight/tyche/blob/bd2354c2bea04b6421b2a4ab734413bacbe6fba7/crates/tyche-core/Cargo.toml) | 0.5.0 | publish permitted by manifest | — |
| [`tyche-moirai`](https://github.com/ryancinsight/tyche/blob/bd2354c2bea04b6421b2a4ab734413bacbe6fba7/crates/tyche-moirai/Cargo.toml) | 0.4.0 | publish=false | `tyche-core` |
| [`tyche-uncertainty`](https://github.com/ryancinsight/tyche/blob/bd2354c2bea04b6421b2a4ab734413bacbe6fba7/crates/tyche/Cargo.toml) | 0.4.0 | publish=false | `tyche-core` |

## F22 adapter qualification candidate (2026-12-06)

Base `addb85000ccf6c9d914e62a9f054f34c544e76de`. The locked provider graph uses Eunomia 0.12.1 (registry), Moirai core/executor 0.12.0 at `5a38c1bac7e857a4bd4de356a8a8f752be13ebe3`, and Consus core 0.5.0/Zarr 0.6.0 at `1fdb74640922f91d5e4d09f64de138414bc3559c`. These are observed dependency identities, not independent F01/F04/F11 qualification.

- `dispatch_contract::seeded_replay_matches_independent_bits_across_worker_counts`: stream v2, seed `0x54594348455f4c48`, eight strata, second coordinate, unit bounds. Independent Python integer Mix13 and binary64 evaluation gives affine stride 1, offset 4, and exact ordered response bits; compare all eight slots for 1, 2 and 4 workers with chunk width 3. Reverse the production sample index as a negative control; restore and rerun.
- `archive_roundtrip::filesystem_reopen_preserves_replay_payload_and_missing_key_error`: write a fixed 12-byte test payload with v2 and seed, drop the writer, independently read the filesystem bytes, reopen the store and reject a missing key. This is orderly reopen, not crash durability, authenticated data integrity, or the planned versioned study schema.
- Reproduce with `cargo test --locked -p tyche-moirai --all-features --test dispatch_contract`, `cargo test --locked -p tyche-consus --all-features --test archive_roundtrip`, and `cargo run --locked -p tyche-uncertainty --example reproducible_study`. The dedicated workflow records the locked graphs and native Linux, Windows and macOS receipts. No production algorithm, dependency, memory allocation or version change is proposed; no throughput improvement is claimed.

Exact integrated [native evidence](https://github.com/ryancinsight/tyche/actions/runs/47679597606) passed on Linux, Windows and macOS, including reversed-index rejection on Linux; [full CI](https://github.com/ryancinsight/tyche/actions/runs/47679598150) passed 127 tests and 21 doctests. Merged `d9231aff7572f4568164842d8b19aa8d2285d6ea`. Product-specific Helios/Kwavers/CFDrs seeded cases, independent incoming provider acceptance, full F22 handoff, archive/schema gates, and release qualification remain open. Private adapters remain unpublished.

### Mean-only migration boundary

Kwavers at `06dcbb2a446904d1b1341561b078f60de65f145f` uses retired `Moments` for calibration score mean, per-point ensemble variance, mean of those variances and running uncertainty history. Use `CheckedMoments` for the per-point variance only; use `CheckedMean` for the other three reductions, propagate typed errors at fallible boundaries and do not add an unneeded second-moment failure. This exposes the existing bagging/Morris kernel, not a new estimator. Candidate tests and example are not yet product acceptance. No downstream dependency change before qualification.

Mean-only #204: merged b3bd95a72438423e4e374f34c680399570ff46b6; [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47685323277/job/146195425998) 2/2 tests, predecessor E0432, hosted median 1.633048/5.519626 ms and 24/32 B for mean-only/checked moments (524288 observations, nine measurements). [CI](https://github.com/ryancinsight/tyche/actions/runs/47685323580) and six workflows passed. F22 product rehearsals pinned to this provider: [Helios #253](https://github.com/ryancinsight/helios/pull/253), [CFDrs #624](https://github.com/ryancinsight/CFDrs/pull/624), [Kwavers #1635](https://github.com/ryancinsight/kwavers/pull/1635) (coordinate its existing owner and repin after release). Draft product paths, not accepted handoffs. Core 0.6.0 manifest candidate may not merge until named milestone, incoming/outgoing provider, release and reviewed native gates pass. Merging the version bump automatically triggers trusted publication.

### 0.6.0 qualification follow-up (2026-12-06)

- Release candidate PR #205 head `9b13f7f73a658bee7352efadb1cef435900c50d0`: [archive/MSRV job](https://github.com/ryancinsight/tyche/actions/runs/47691022308/job/146213269339) passed package, dry run, clean extracted archive consumer and Rust 1.95.0 execution; candidate archive SHA-256 `74cda4db20b7a68f88d77a3eff98b80a3ab4fbf0501b3c983d516de6036db934`. [Blocking registry SemVer](https://github.com/ryancinsight/tyche/actions/runs/47691022308/job/146213269723) verified registry 0.5.0 archive `a12033b30ac563da142ff2f0536e7736c59f691e3adcdebb245aa040a36c626c`, reported removed Moments exports and accepted the pre-1.0 minor as a major compatibility increment. Replay and F22 adapter workflows passed. [CI aggregate](https://github.com/ryancinsight/tyche/actions/runs/47691022381/job/146213842139) refuses draft as intended; do not bypass.
- [Helios source rehearsal](https://github.com/ryancinsight/helios/actions/runs/47690880695) at `c7e73c7c8c3b180b527b4c09b24b4f523b8226b9`: full CI green, 342/342 nextest, seeded imaging reference. [CFDrs source rehearsal](https://github.com/ryancinsight/CFDrs/actions/runs/47690153818) at `aef494155d274a4b19dbc88895104e594bc93886`: full CI green, 3306 tests passed over 3 shards. Both use merged source b3bd95a, not the registry candidate. Kwavers draft source rehearsal remains 31/31 with predecessor numerical red; full ready-only CI and registry reruns remain outstanding.
- New incoming-provider workflow checks isolated registry Eunomia 0.12.1 identity and exact signed subnormal dyadic powers for f32/F32/f64/F64/F16/Bf16 at Rust 1.95 plus layout and independent rational F16 reciprocal carry. Runs exact locked Moirai provider executor library tests on three hosts and Consus Zarr byte/malformed and compression filter-order tests at the locked Git revisions. Provider repository runs use provider locks (not assumed identical transitive closure); Tyche adapter tests remain the product-level witness. Results pending; this does not establish complete provider-wide F01/F04/F11 acceptance, nor change provider code or production algorithms. Installed-state on the actual Atlas workstation remains unverified; hosted checkouts are not that evidence. Registry remains 0.5.0. No new performance or memory improvement claimed.

### 0.6.0 exact-head incoming and registry follow-up (2026-12-06)

- Candidate `4fb99554da7de2e204d4b86dad605ee65270aef1`: [incoming qualification](https://github.com/ryancinsight/tyche/actions/runs/47697484014) 5/5 jobs; locked Moirai executor library Linux 205/205, macOS 204/204, Windows 205/205. F01 and F11 tested subsets passed. [Full verify](https://github.com/ryancinsight/tyche/actions/runs/47697484485/job/146233679568) 129/129 nextest, 21 doctests, both named milestone selections and examples; aggregate red only for deliberate draft guard. [Package and registry SemVer](https://github.com/ryancinsight/tyche/actions/runs/47697484461) passed; archive SHA-256 `85bbe710e9a2f93ff17d7cb94eaf78ef5bf8692886c45711ad5089d257a3762a`. [Replay](https://github.com/ryancinsight/tyche/actions/runs/47697484036) and [F22 adapters](https://github.com/ryancinsight/tyche/actions/runs/47697484013) passed.
- Add a read-only, separate post-publication runner to the existing trusted-publish workflow. It resolves the exact manifest version from crates.io with isolated Cargo home and target, validates the lock source, cache archive SHA-256 and archived source revision, then runs the same numerical reference as archive rehearsal and exact stream-v2 replay plus v1 rejection. Reuse the provenance check on registry 0.5.0 in the prepublication replay workflow. New head qualification pending; registry 0.6.0 not published.
- Remaining: actual Atlas workstation installed-state assertions, full selected-provider acceptance and backlog correctness reconciliation, ready-only CI, publish, independently verify registry, repin consumer PRs, record released revision in Atlas. Concurrent #206 is the 0.7 bootstrap branch; do not merge it into the 0.6 release.


### Release receipt controls (2026-12-06)

Reviewed candidate `f4fbe47b656a1cdca7ff3a6add46996aabea755c`: [verify](https://github.com/ryancinsight/tyche/actions/runs/47699868063/job/146241222960) 129/129 nextest, 21 doctests, retry lattice, distinct rejecting draws and counter parity. [Package/SemVer](https://github.com/ryancinsight/tyche/actions/runs/47699867981), [incoming](https://github.com/ryancinsight/tyche/actions/runs/47699867516), [F22](https://github.com/ryancinsight/tyche/actions/runs/47699867466) and [replay](https://github.com/ryancinsight/tyche/actions/runs/47699867464) passed; CI aggregate rejects draft intentionally. Retry mutation evidence at [#184](https://github.com/ryancinsight/tyche/actions/runs/47602330247/job/145933137867). The retry correction is implemented, board acceptance reconciliation remains. Benchmark header and ADR 0007 range wording contain the requested qualifications; isolated-core measurement and owner acceptance not established.

New package gate runs 13 synthetic receipt tests (one valid, twelve invalid). These are not registry evidence. No production Rust, version or performance change. Exact-head qualification pending; actual Atlas workstation installed-state, publication, registry consumer adoption and Atlas pin remain outstanding.

### 0.6.0 named exits and open-board sweep (2026-12-06)

Reviewed exact candidate `26761f51b875d93230c08b2247a420d430abad4c`. [Native verify](https://github.com/ryancinsight/tyche/actions/runs/47715456582/job/146290559491) passed 129/129 workspace nextest, 21 doctests, locked retained member access, counter-coordinate parity, both named milestone exit selections and both executable examples (including independent frozen bagging reference). [Bagging mutation](https://github.com/ryancinsight/tyche/actions/runs/47715456242/job/146290558621): 12 tested, 8 caught, 4 unviable, no missed or timeout. [Package and blocking registry SemVer](https://github.com/ryancinsight/tyche/actions/runs/47715456672), [replay](https://github.com/ryancinsight/tyche/actions/runs/47715456279), [adapter](https://github.com/ryancinsight/tyche/actions/runs/47715456248) and [incoming](https://github.com/ryancinsight/tyche/actions/runs/47715456234) passed. [Aggregate](https://github.com/ryancinsight/tyche/actions/runs/47715456582/job/146290942025) deliberately rejects drafts. No production source or registry change in this sweep.

Retire six completed open-board items (original acceptance text retained at [reviewed board](https://github.com/ryancinsight/tyche/blob/26761f51b875d93230c08b2247a420d430abad4c/backlog.md)):

- Retry coupling: merged [#184](https://github.com/ryancinsight/tyche/pull/184), stream version 2, finite lattice and independently derived rejecting-draw vectors, [native predecessor and eight production constant mutations](https://github.com/ryancinsight/tyche/actions/runs/47602330247/job/145933137867); reviewed exact-head tests and dated revisions in ADR 0003 and 0005. Not a proof of global domain disjointness.
- Bagging bound: merged [#177](https://github.com/ryancinsight/tyche/pull/177), [red/green](https://github.com/ryancinsight/tyche/actions/runs/47575082018/job/145846449208), retained member access without scalar bound passes the exact locked selection above.
- Counter step parity: merged [#175](https://github.com/ryancinsight/tyche/pull/175), [even-step mutations including regenerated vectors](https://github.com/ryancinsight/tyche/actions/runs/47573392315/job/145841140110), [merged CI](https://github.com/ryancinsight/tyche/actions/runs/47575154185) and exact selection above passed.
- Benchmark record: all three pairs of old/new string predicates checked on exact source; header distinguishes slope/median, saved baseline, machine metadata and rounded moments; ADR 0007 distinguishes normal and exceptional quotient regimes. This does not satisfy the isolated measurement or ADR owner acceptance.
- Bagging slack: merged [#183](https://github.com/ryancinsight/tyche/pull/183), [old-pass/new-fail production mutation](https://github.com/ryancinsight/tyche/actions/runs/47594440767/job/145908022412), tightened 2 M EPSILON L bound; exact retained prediction selection passed above.
- Board ordering: previous candidate moved the complete retry block byte-for-byte to the first position; checked the old/new block equality and priority sequence before retiring the solved correctness item. There is no longer an open correctness block on this reviewed board; the ordering predicate was defined only while one exists.

Keep mutation workflow item open until its remaining default-branch and scratch-directory evidence is satisfied. Keep statistical milestone, ladder review, ADR owner acceptance, isolated benchmark and installed-state gates open. Final source-to-registry consumer adoption and Atlas pin remain unqualified. No additional performance claim; native Rust ran on hosted CI, not the Atlas workstation.


### 0.7.0 external Core consumer acceptance (candidate)

The existing `tests/consumer/release_reference.rs` is used by both the clean extracted archive workflow and post-publication registry workflow with default features disabled. The candidate extends it with whole-row paired evaluation, block and stratum replay, and independent BCa ranks; this establishes a public package contract only after the fresh native Rust-floor run. It does not replace product-specific F22 handoffs or the physical schema provider boundary. Do not repin products before qualified publication.
