# ADR 0006: Tyche release scope for 1.0

- Status: Accepted
- Change class: minor
- Date: 2026-11-12
- Revised: 2026-11-24, ensemble-bagging seam delivered (ADR 0009); planned versions 0.6.0 and 0.7.0 because `tyche-core` 0.5.0 is published (tag `tyche-core-v0.5.0`, crates.io)
- Revised: 2026-11-24, M-uq-closure exit narrowed to the named bagging test and the whole-package `cargo test -p tyche-core --locked --all-features` moved from `exit:` to `standing:` (nextest and `test --doc` there), because an exit check names one feature and a whole-package run is a regression gate; the standing line preserves the old check, so nothing is weakened; evidence: `backlog/milestones.md:3-4` in PR #144
- Revised: 2026-11-24, installed-state condition added to M-uq-closure `standing:`, because the roadmap rules put the installed-state assertion on the first milestone and the ladder had none once TYCHE-BAGGING-001 removed the last open correctness item; the conformance scan has no row reading git configuration (`scripts/atlas-conformance.py` at Atlas 3272746: `member_gate_versions` compares hook file contents, `cache_retention_policy_missing` reads the root `.cargo/config.toml`), so the line names the direct commands; evidence: `backlog/milestones.md:4`

- Revised: 2026-12-05, proposed expanded statistics, inference and error-propagation scope per maintainer direction; retain original UQ/schema and release gates. The expanded targets are planned, not verified releases.
- Revised: 2026-12-21, version targets replaced by the patch-level train in [roadmap-1.0](../roadmap-1.0.md): `tyche-core` 0.7.0 through 0.7.4 are published, additive capability now ships in 0.7.x patches, and all breaking changes are collected into one 0.8.0; scope, ownership and gates in this ADR are unchanged.

## Context

Tyche (`tyche-core` sampling/UQ core + Moirai/Consus adapters + facade,
workspace 0.4.0) is the Atlas stack's reproducible uncertainty-study
provider: counter-addressed streams, random-access LHS and Sobol designs,
discrete/importance sampling, bootstrap indices, Morris/Saltelli
estimators, and versioned study execution. Sampling breadth (TYCHE-003)
and the multi-output sensitivity closure (TYCHE-004) are delivered, as is the
ensemble-bagging trainable-model seam ([ADR 0009](0009-retained-state-trainable-models.md));
two open scopes remain: the versioned study schema and the crates.io
release automation.

## Decision

Expand the ladder in [backlog/milestones.md](../../backlog/milestones.md) and [statistics/UQ roadmap](../statistics-uq-v1.md). 0.5.x is compatible released-line repair only; 0.6.0 qualifies existing UQ and adds descriptive statistics/covariance; 0.7.0 retains the versioned schema gate and adds provider resampling intervals; 0.8.0 delivers first-order measurement uncertainty; 0.9.0 joint nonlinear propagation; 0.10.0 declared distribution, inference and regression subset; 0.11.0 cross-Atlas consolidation; 1.0.0-beta.1, rc.1 and stable release retain exact-artifact and authority gates.

Tyche owns domain-independent statistical estimators and interval algorithms; consumers choose the estimator, confidence/coverage policy and domain model. Aequitas owns units; Eunomia scalar primitives; Leto/Coeus array/device execution and differentiation; Athena factorization; Moirai scheduling; Consus persistence. Core remains no_std + alloc with no runtime or storage dependency; no direct Coeus or Athena dependency in Core. Optional integration requires graph review. Consus manifest-last establishes logical completeness only until durability is qualified. Full external-library parity and unsupported model families are not claimed at 1.0. The canonical [checklist](../checklist.md) records exact reviewed evidence; no registry publication or account-setting claim without release authority.

## Rejected alternatives

- Plan 1.0 as a single release: rejected because UQ closure and schema
  persistence are independently verifiable slices with an order between
  them (the schema versions what the estimators produce; propagation and inference have independent evidence gates).
- Keep roadmap implicit in backlog sections: rejected because stack
  policy requires a runnable capability-oriented milestone ladder.

## Consequences

- Open backlog sections carry `Milestone:` assignments and name the exit
  check they serve.
- Milestones close only when exit checks pass on fetched default commits;
  1.0 release/publication remains authority-gated.
- This ADR is rewritten in place as scope evidence changes.
