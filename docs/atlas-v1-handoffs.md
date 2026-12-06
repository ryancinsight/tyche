# tyche Atlas v1 release handoffs

Atlas audited [`bd2354c2`](https://github.com/ryancinsight/tyche/commit/bd2354c2bea04b6421b2a4ab734413bacbe6fba7) on 2026-12-02. Default [`7d0c3370`](https://github.com/ryancinsight/tyche/commit/7d0c3370e7cb3b847b5fe7bd84f73cb483364813) is a separate candidate (Merge pull request #159 from ryancinsight/test/tyche-correlation-range-002-evidence). Compare its manifest changes before moving Atlas. Start with **Core 0.5.x → 0.6.x; private integrations separately** and choose exact package candidate numbers through the local release plan.

[Atlas provider and consumer contracts](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/README.md#provider-changes-and-consumer-acceptance) · [Atlas patch sprint checklist](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md) · [Full crate dependency inventory](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/dependencies.tsv)

[Expanded statistics/UQ release ladder](statistics-uq-v1.md) · [Tyche release checklist](../checklist.md)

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
