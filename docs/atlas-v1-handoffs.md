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
