# Tyche release checklist

All boxes are intentionally open until evidence on an exact reviewed revision exists. See [roadmap](docs/statistics-uq-v1.md), [milestones](backlog/milestones.md) and [backlog](backlog.md).

| Target | Completion evidence | Status |
| --- | --- | --- |
| 0.5.1 / 0.5.2 if needed | Released tag/registry receipt, replay and compatible repair fixtures | pending |
| 0.6.0 / 0.6.x | Stable covariance/summary oracles, bagging, stream correctness, first adoption | pending |
| 0.7.0 / 0.7.x | Independent bootstrap intervals, schema reader and corruption/replay tests | pending |
| 0.8.0 / 0.8.x | Covariance/Jacobian, signed covariance, units, PSD and cancellation fixtures | pending |
| 0.9.0 / 0.9.x | Nonlinear joint sampling, coverage and reproducibility, quantified MC error | pending |
| 0.10.0 / 0.10.x | Distribution, inference, regression reference cases and parity matrix | pending |
| 0.11.0 / 0.11.x | Atlas callsite ledger and tested consumer migrations | pending |
| 1.0.0-beta.1 | API/support freeze and dependency graph | pending |
| 1.0.0-rc.1 | Exact artifact/native/platform/consumer rerun | pending |
| 1.0.0 | All gates, release receipt and reviewed authority | pending |

## Capability gates

- [ ] TYCHE-STAT-001: descriptive, weighted and covariance contracts and NIST StRD oracles; native precision and allocation evidence.
- [ ] TYCHE-RESAMPLE-001: independent interval fixtures; deterministic and dependence-aware resampling semantics.
- [ ] TYCHE-005: manifest-last reader/writer schema and negative controls; document Consus durability boundary.
- [ ] TYCHE-PROP-001: covariance/Jacobian propagation, physical dimensions, PSD and shared-source checks.
- [ ] TYCHE-PROP-002: joint Monte Carlo propagation, nonlinear witness, sampling/coverage uncertainty and replay.
- [ ] TYCHE-INFER-001: supported distributions/inference/regression scope, reference matrix, hypothesis/interval semantics.
- [ ] TYCHE-ATLAS-001: pinned all-member inventory and consumer owner acceptance; remove redundant local algorithms.
- [ ] Existing TYCHE-STABLE-QUALIFICATION, correctness, documentation, replay, benchmark and adapter items remain applicable; reconcile stale entries against current source without marking unrun tests passed.

## Required for every increment

- [ ] Exact base/head, package version, semver classification, dependency graph, feature set and native platform recorded.
- [ ] Estimand, assumptions, units, missing/invalid policy and numerical domain documented before implementation.
- [ ] Independent analytic/certified/high-precision fixtures; failing-before/passing-after test and mutation/negative controls with derived tolerance.
- [ ] Native f32/f64/F32/F64 evidence when supported; no_std check, fmt, strict Clippy, locked nextest, doctests, rustdoc and executable book examples.
- [ ] Reproducibility and floating-point range/roundoff checks, allocation and runtime comparison with uncertainty; no weakened gate.
- [ ] Architecture, conformance, supply-chain and hosted CI pass; actual device evidence for device claims.
- [ ] Consumer regression at exact provider version; no duplicate implementation remains unless justified in ledger; published dependency closure or reviewed private source.
- [ ] README, rustdoc, book, changelog, migration guide, parity matrix and gap audit updated; any limitations explicit.
- [ ] Review release archive and external clean consumer; no unsupported registry or durability claim. Release only under explicit authority.

## Evidence ledger (append one row per completed patch/minor/pre-release)

| Package/version | Base/head | Tests/oracle & results | Platform/features | Consumer lock/receipt | Perf/memory | Review/CI |
| --- | --- | --- | --- | --- | --- | --- |
| planned | — | — | — | — | — | — |
