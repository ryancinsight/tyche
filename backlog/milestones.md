# Milestone ladder ([ADR 0006](../docs/adr/0006-release-scope-1-0.md))

Version targets in parentheses are superseded by the patch-level release train in [roadmap-1.0](../docs/roadmap-1.0.md); the named exits below are unchanged.

All version targets are planned for Core; adapters version separately. Full standing release gates apply to every milestone. Named tests/examples not present yet are assigned deliverables in the [backlog](../backlog.md), not evidence of success.

<a id="M-uq-closure"></a> <a id="M-statistics"></a> **M-statistics** (0.6.0) needs: (none) — qualify retained UQ and stream contracts before accepting descriptive statistics and covariance.
- exit: predict retained member-fit mean for all four scalars — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=bagging::bagged_prediction_is_the_member_mean_and_reuses_fitted_state_for_every_scalar)'`; `cargo run -p tyche-core --example book_bagging` (existing book example; verify independent oracle).
- exit: reproduce retained member predictions in replicate order without refitting or allocation — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=bagging::member_predictions_equal_the_independent_products_for_every_scalar)'`; `cargo run --locked -p tyche-core --example book_bagging`.
- standing: no open correctness item; `cargo nextest run -p tyche-core --locked --all-features` and `cargo test --doc -p tyche-core --locked --all-features` pass; installed-state, run at the checkout root (the conformance scan reads no git configuration, so these commands are the assertion): `git config --get include.path` exits 0 and prints a config path, `test -x "$(git config --get core.hooksPath)/pre-push"` exits 0, and `grep '^target-dir' ../.cargo/config.toml` prints one `target-dir` line (`D:/atlas/target` on this host).
- exit: reproduce certified and analytic summaries — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=statistics_reference::certified_moments_and_covariance)'`; `cargo run -p tyche-core --example statistics_reference`.
- standing: TYCHE-STAT-001; [checklist](../docs/checklist.md).
<a id="M-study-schema"></a> **M-study-schema** (0.7.0) needs: M-statistics — reproducible resampling and versioned study archive.
- exit: recover complete versioned study and reject corrupt/incomplete records — `cargo nextest run -p tyche-consus --locked --all-features --test archive_roundtrip -E 'test(=study_schema_roundtrip_and_corruption)'`; `cargo run -p tyche-uncertainty --example study_schema`.
- exit: match enumerated bootstrap interval — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=resampling_reference::enumerated_bootstrap_interval)'`; `cargo run -p tyche-core --example resampling_reference`.
- standing: TYCHE-005, TYCHE-RESAMPLE-001; no durability claim without Consus.
<a id="M-propagation"></a> **M-propagation** (0.8.0) needs: M-study-schema — typed correlated uncertainty propagation.
- exit: recover analytic joint-output covariance — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=propagation_reference::correlated_joint_output_covariance)'`; `cargo run -p tyche-core --example propagation_reference`.
- standing: TYCHE-PROP-001; units, PSD, independent oracle, uncertainty budget and performance checks.
<a id="M-nonlinear"></a> **M-nonlinear** (0.9.0) needs: M-propagation — nonlinear joint sampling with quantified error.
- exit: match analytic nonlinear moments — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=monte_carlo_reference::nonlinear_normal_square_moments)'`; `cargo run -p tyche-core --example monte_carlo_reference`.
- standing: TYCHE-PROP-002; coverage, bounded convergence and replay.
<a id="M-inference"></a> **M-inference** (0.10.0) needs: M-nonlinear — declared inference and regression subset.
- exit: reproduce certified regression and ANOVA — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=inference_reference::certified_regression_and_anova)'`; `cargo run -p tyche-core --example inference_reference`.
- standing: TYCHE-INFER-001; distribution tails, hypothesis tests and parity ledger.
<a id="M-consumer-closure"></a> **M-consumer-closure** (0.11.0) needs: M-inference — shared Atlas statistical ownership.
- exit: reproduce migrated Kwavers bootstrap and covariance fixture — `cargo nextest run -p tyche-core --locked --all-features --test main -E 'test(=consumer_reference::kwavers_bootstrap_and_covariance_contract)'`; `cargo run -p tyche-core --example consumer_reference`.
- standing: TYCHE-ATLAS-001; exact consumer PR evidence and full member inventory, F01/F04/F11/F22.
<a id="M-1.0"></a> **M-1.0** (1.0.0-beta.1 → 1.0.0-rc.1 → 1.0.0) needs: M-consumer-closure — stable release (authority-gated).
- exit: independently read the versioned study and reject mismatched archive — `cargo nextest run -p tyche-consus --locked --all-features --test archive_roundtrip -E 'test(=independent_reader_rejects_inconsistent_archive)'`; `cargo run -p tyche-uncertainty --example study_reader`.
- standing: `cargo fmt --all -- --check`, `cargo clippy --workspace --locked --all-targets --all-features -- -D warnings`, `cargo test --workspace --locked --all-features`, `cargo test --workspace --locked --doc --all-features`, `cargo doc --workspace --locked --no-deps --all-features`, no_std Core, SemVer and publish dry-run gates, independent consumer installs, Atlas conformance, benchmark and documentation checks; no open correctness item. Keep private adapters on declared distribution channel. Beta scope freeze and RC exact artifact review. See [checklist](../docs/checklist.md).
