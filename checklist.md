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

## Qualified implementation slices (not package releases)

| Backlog item | Reviewed source and merge | Native evidence | Remaining scope |
| --- | --- | --- | --- |
| TYCHE-DOCS-001 | [#176](https://github.com/ryancinsight/tyche/pull/176), `c19a6c3c0d123db88cc6e09cf2cb6eb4adf22cdf` → `78bb8f912b6374358b65aacbb6fbbc2890048cdf` | [CI](https://github.com/ryancinsight/tyche/actions/runs/47570419519), [fresh consumers](https://github.com/ryancinsight/tyche/actions/runs/47570419289/job/145831727078): registry 0.5.0 and private facade 0.4.0, locked checks and execution | Existing release and consumer-handoff gates remain open |
| TYCHE-GAMMA-3-DEDUP-001 | [#178](https://github.com/ryancinsight/tyche/pull/178), `fdb17811612ad7522171efe5db94ca1058830967` → `c63aebf4a51a69acc622ce8f66789a39a258e648` | [CI](https://github.com/ryancinsight/tyche/actions/runs/47573247769/job/145840678113): 75/75 tests, 19 doctests; four-scalar allocation and midpoint witnesses pass; one integration helper, five bare layout-test functions | Test-only consolidation; no production timing claim |

Counter parity regression: [#175](https://github.com/ryancinsight/tyche/pull/175) `bcebf119fd5800cd50d9be24a135901a22973159` → `9c724a54cb7cef234c3e1aee4c69f76f36942fb5`. [Native mutation job](https://github.com/ryancinsight/tyche/actions/runs/47573392315/job/145841140110) verifies both even-step failures even with regenerated replay vectors; restored source passes. No production code or replay change. Exact locked nextest selection and merged-head verification remain open; no milestone closure.

Bagging retained-state access: [#177](https://github.com/ryancinsight/tyche/pull/177) merged after [native red/green](https://github.com/ryancinsight/tyche/actions/runs/47575082018/job/145846449208) and CI; red E0599, green exact Cargo test, no prediction or allocation change. The named locked nextest receipt remains open.

Covariance [#174](https://github.com/ryancinsight/tyche/pull/174) merged as `712f8ee5fca97097810f302d03ec7c67d50b1aef` after [integration verify](https://github.com/ryancinsight/tyche/actions/runs/47589610524/job/145892635834): 84 native tests, 19 doctests, locked targeted regressions, executable example and zero-allocation witness. [NIST red](https://github.com/ryancinsight/tyche/actions/runs/47575375715/job/145847368183) and [green](https://github.com/ryancinsight/tyche/actions/runs/47575479870/job/145847688752) preserved. Hosted median ns per 524288 rows for widths 1/2/8: original 3434264/19640929/146387861; integrated candidate 3848888/16292735/147451930; state bytes 24/56/584 to 32/72/648. These descriptive timings are not isolated confidence bounds. No release or full statistical milestone qualification.

## Evidence ledger (append one row per completed patch/minor/pre-release)

| Package/version | Base/head | Tests/oracle & results | Platform/features | Consumer lock/receipt | Perf/memory | Review/CI |
| --- | --- | --- | --- | --- | --- | --- |
| planned | — | — | — | — | — | — |

Bagging aggregation tolerance (TYCHE-BAGGING-SLACK-001): candidate `78fc666fc1ce6387e788ed6b95e66e40ed3a5138` uses the finite-roundoff bound for the eight-member positive fixture. [Exact-head mutation log](https://github.com/ryancinsight/tyche/actions/runs/47589648556/job/145892757180) confirms locked targeted nextest (2/2), measured margins for both inputs and four scalars, executable example and actual old-pass/new-fail production mutation. [CI](https://github.com/ryancinsight/tyche/actions/runs/47589648917) passed on prior base; [Integrated CI](https://github.com/ryancinsight/tyche/actions/runs/47594441171) and [mutation lanes](https://github.com/ryancinsight/tyche/actions/runs/47594440767/job/145908022412) passed; merged #183 as `30144f0593b4b772332e67208f18916b6c7ae2ad`. 85 native tests and 19 doctests passed. No production or release change. No production performance change claimed.

Retry coupling (TYCHE-RETRY-COUPLING-001): [#184](https://github.com/ryancinsight/tyche/pull/184) candidate v2 replay boundary. Independent modular integer oracle qualifies both finite lattice boxes and two rejected-first-word known answers; native red/green and integration pending. No release claim.

Retry schedule: Native exact candidate `8e076fc3135bca013c4e2ab81dce7a8eee5250e7`: [retry qualification](https://github.com/ryancinsight/tyche/actions/runs/47595013637/job/145909849031) passed all five locked witnesses, three test-only predecessor failures and release timings (524288 draws, nine samples). Candidate/predecessor median ns per batch: population 32: 631284/621337 (+1.6%); population 2^63+1: 6504754/3826171 (+70.0%); both 16 B state, rejecting fill zero heap allocations. Hosted descriptive timings, not isolated confidence intervals. Correctness takes precedence over coupled retries; investigate stress-path cost. The [verify job](https://github.com/ryancinsight/tyche/actions/runs/47595014015/job/145909850024) passed 90 native tests and 19 doctests; aggregate refused the draft as designed. Added eight production-constant mutation executions; new exact-head qualification pending. No closure.

Frequency-weighted covariance [#185](https://github.com/ryancinsight/tyche/pull/185): Exact candidate `bc3e57bed331d360d1ebb73f391b35eea69309d3`: [full CI](https://github.com/ryancinsight/tyche/actions/runs/47602362617) 87 tests, 19 doctests; [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47602362478/job/145933239554) both count-discard mutants rejected, targeted locked nextest 2/2, 524288 logical observations, nine samples: expanded 17.513453 ms median vs compressed 8.798104 ms, both 72 B state. Hosted timing only; ordinary-update predecessor and clean consumer comparisons remain open. Integration after #184 requires fresh CI. No milestone closed.

Reliability-weighted candidate: test-only predecessor `d763ff66c242b4131f29cd280803695efb39fc6c`, typed failures, analytic weighted denominator, dominant-weight cancellation and effective count oracle, four-scalar/partition/scale fixtures, allocation and native comparison. All native evidence pending; no milestone closure.

Native candidate 6e68e9b: [qualification](https://github.com/ryancinsight/tyche/actions/runs/47607780880/job/145950237610) 2/2 targeted tests passed; floor-rank mutant failed exact value assertion. 32768 queries, nine timings, borrowed view reuse 0.109274 ms median vs repeated validation 26.823087 ms, view 16 B. Hosted descriptive timings, not isolated benchmark; sorted-input contract is unchanged. Integrated revision requires fresh gates.

Native candidate f849ba0: [qualification](https://github.com/ryancinsight/tyche/actions/runs/47607671980/job/145949905626) test-only predecessor rejected unresolved import, 3/3 native reference tests passed; 524288 rows, nine timings, checked 7.962358 ms median / 32 B vs legacy 3.638755 ms / 24 B. Correctness improvement costs ~2.19x time and 8 B state; hosted descriptive measurements, not isolated benchmark. Integrated revision requires fresh gates.

MAD candidate (stacked on robust order statistics): independent doubled-integer oracle agrees on 93,750 small ordered-tuple prefixes; caller-independent sorted-distance two-run selection, O(n) time, O(1) extra storage. Native four-scalar, exhaustive sort, extreme-range, allocation and mutation qualification and release timing pending. No milestone closure.

MAD dedicated native evidence at `034deb9`: [qualification](https://github.com/ryancinsight/tyche/actions/runs/47612414811/job/145964842772) passed three locked targeted tests, test-only predecessor rejection and upper-rank production mutation. 128 queries, 4096 observations, nine samples: sorted scratch 8.086540 ms median vs two-run selection 0.365532 ms; descriptive hosted measurements. Full CI failed rustfmt on the example, corrected in `6e1d963`; integrated exact-head gates pending.

M-statistics named exit candidate: test-only predecessor `fd785a48e572706f091be36fb405b31cc210bc2a`; exact named statistics and bagging nextest receipts, executable reference, scalar count-discard mutation and allocation/timing qualification pending. No capability or release gate marked complete.

Population shape candidate: unadjusted skewness/excess kurtosis, normalized batch with shared checked mean/variance; independent rational references, conservative interval error analysis and binary32/64 permutation emulation. Native four-scalar, extreme-scale, allocation, raw-kurtosis mutation and comparative timing pending. No milestone closure.

Multivariate reliability covariance candidate: shared kernel and width-one facade, four-scalar signed matrix, scale/merge, dominant-weight and atomic failure fixtures. Native verification pending.


Reviewed population shape #191 head `021df3a7577fe81d1d468fc4877f85853a64ee7e`, merged `f9ccd1a00a743a4959ccee20ab6807de5d6abe17`: [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47626424669/job/146008811515) passed 3 targeted tests, predecessor E0432 and raw-kurtosis mutation rejection; [CI](https://github.com/ryancinsight/tyche/actions/runs/47626424807) passed 108 tests and 19 doctests. Ordinary reference 0.497433 ms, checked shape 6.817496 ms median per 128 x 4096 observations, result 16 B. Hosted descriptive measurements; optimization remains open. Multivariate candidate `40e1caf` [qualification](https://github.com/ryancinsight/tyche/actions/runs/47626461914/job/146008928406) passed 5 tests, both production mutations and predecessor rejection; scalar benchmark 3.924474/6.761632 ms and 32/56 B. [CI](https://github.com/ryancinsight/tyche/actions/runs/47626462407) passed 107 tests, 19 doctests. Fresh integration qualification required; no release gate closed.

Ensemble migration candidate: test-only predecessor `63013d74e6cec4eef8322a04602aef5fffa2c942`; typed error and certified NIST regression, zero-allocation measurement, executable study and timing pending. No external registry consumer receipt yet.


Ensemble candidate `98fead4c2b06add4a320e1cb25415a6bf954738d`: [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47626519944/job/146009109644) passed 2 tests, E0308 test-only predecessor and numeric example predecessor failure. Hosted median 2.853211/7.462428 ms (524288 observations), state 24/32 B. [CI](https://github.com/ryancinsight/tyche/actions/runs/47626520174) 107 tests, 19 doctests. Fresh integration required; no release gate closed.


Multivariate reliability #192 integrated head `dff275e626db3987afd1316fcbafc8f762a7c241`, merged `73cf153f5e418207dd7912c9a9c54e84a0f15c93`: [CI](https://github.com/ryancinsight/tyche/actions/runs/47631824912) 110 tests and 19 doctests; [reliability lane](https://github.com/ryancinsight/tyche/actions/runs/47631824620/job/146025892535) 5 green, both predecessors and two production mutations rejected, scalar timing 3.917983/6.740924 ms. [Frequency lane](https://github.com/ryancinsight/tyche/actions/runs/47631824624/job/146025892536) 2 green and both count mutations rejected, 12.246574/6.149521 ms, 72 B. No multivariate timing claim; full release gate remains open.
Ensemble integrated candidate `126ac241ac91b301ad8912f5bf52b14d66c5d365`: [CI](https://github.com/ryancinsight/tyche/actions/runs/47631940494) 110 tests, 19 doctests; [qualification](https://github.com/ryancinsight/tyche/actions/runs/47631940173/job/146026255603) 2 green, expected predecessor failures, median 2.319752/4.584071 ms (524288 rows), state 24/32 B. Requalify on new integration head.

Bagging mean consolidation: test-only predecessor `7907c154eda1055a253703480cc138f0d915c95e`, independent exact mean origin + 3/4, correctly rounded origin + 1 versus legacy origin in binary32/64. Native red/green, exact typed failures, allocation/state and comparative timing evidence pending; prior bagging production mutation and cargo-mutants gates retained.

Initial bagging candidate `b54d99f`: [native lane](https://github.com/ryancinsight/tyche/actions/runs/47632323864/job/146027468755) passed 13 integration tests and both numerical red witnesses, but no_std unit test used unavailable println macro, blocking layout/timing and mutation baseline. Corrected by retaining the assertion without output, and applying exact rustfmt diagnostics; fresh integrated qualification pending.

Ensemble #194 reviewed head `e685f30621e927438fcbca99b82a66f99899c3ff`, merged `b8d20a69925288b4baaf604bd777db06236c015f`: [native](https://github.com/ryancinsight/tyche/actions/runs/47632451257/job/146027877520) two green tests, type and numerical predecessor rejected, 524288 rows median 2.856507/5.213067 ms, state 24/32 B; [CI](https://github.com/ryancinsight/tyche/actions/runs/47632451540) passed. Bagging head `27f2f06d80ee155bb5f174fc5a1f152cafc1eb83`: [native](https://github.com/ryancinsight/tyche/actions/runs/47632577163/job/146028267129) 13 tests and layout assertion passed, both numerical predecessors rejected; [cargo-mutants](https://github.com/ryancinsight/tyche/actions/runs/47632577174/job/146028267211) 8 caught, 4 unviable; [aggregation](https://github.com/ryancinsight/tyche/actions/runs/47632577169/job/146028267111) old-pass/new-fail confirmed. Fresh integration gates required; no release claim.

Sobol checked candidate: test-only predecessor `72e03804f4a267bc945399ed72a9d7fdcfe5b1e5`; exact three-row denominator, four scalars, transactional multi-output invalid and overflow rows, existing subnormal and range regressions, allocation and comparative throughput pending. Preserve screening clamp/constant convention explicitly; no release claim.

Sobol #196 original head `e0a5fb647bcb0502dba43661b7562aededf9b1ec`: [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47634537917/job/146034497986) passed 2 targeted, 6 range and 10 statistical tests; numeric and API predecessors rejected. 524288 rows median 3.251462/9.372354 ms, state 48/56 B (legacy/checked). [Full CI](https://github.com/ryancinsight/tyche/actions/runs/47634538051) failed rustfmt; exact diagnostics corrected, integrated verification pending. [Main CI](https://github.com/ryancinsight/tyche/actions/runs/47634589324) passed 116 workspace tests and 19 doctests. No release claim.

Morris candidate: test-only predecessor `bc0ef6a10e527d04c5c0018d014fdab31309b905`; all four scalar types, allocation and late-output rejection, native comparison pending. Population denominator preserved. No release claim.

Sobol #196: reviewed integrated head `cfc323aee662841b403de4a488e35a9720f2788d`, merged `a5676fe7e94a3edd67fadf7e2031273eb8251e9f`. [Full CI](https://github.com/ryancinsight/tyche/actions/runs/47642876248) 118 workspace tests, 19 doctests, no_std, formatting, Clippy and docs; [native](https://github.com/ryancinsight/tyche/actions/runs/47642875770/job/146061030653) 2 targeted, 6 range and 10 statistics tests; numerical and type predecessors rejected. 524288 rows median 2.575758/7.213706 ms, 48/56 B state (legacy/checked); hosted descriptive timing, no release claim.

- Translated-mean recenter candidate: zero/nonzero cancellation witnesses, all four scalars, merge and allocation test, executable reference, old-versus-new covariance throughput and disabled-recenter mutation. Pending exact-head native receipts; no release closure.


- Recenter #198: corrected reviewed head `a6e1c165f15d0c9e83b05e106e73ad7ed64987aa`, merged `c69ac53d2bbcf087a0c13e044a488ce7d3088877`. [Full CI](https://github.com/ryancinsight/tyche/actions/runs/47652043422) and [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47652042952/job/146090077956) passed; 10 covariance regressions, predecessor and disabled-recenter mutant rejected. Native median per 524288 rows width 1/2/8: 3.993422/15.912085/142.946679 ms predecessor, 7.955686/18.156896/153.962340 ms candidate. State unchanged 32/72/648 B. Descriptive timings, no isolated confidence bounds. Post-merge and full release qualification pending.


- Shared standard-deviation range candidate (0.6.0): population and sample policies compute representable roots even when variance underflows; Morris delegates to the same provider method. Four-scalar dyadic oracle, separate predecessor/mutation, zero-allocation witness and executable reference. Native evidence pending; no milestone closure.

- Shared standard deviation #199: reviewed head `012563242b8c8017bb392497121f371544502b4c`, merged `509fc7d2b99c06d0ba92b01905a709dc4a17aec2`; [native](https://github.com/ryancinsight/tyche/actions/runs/47659827312/job/146114567274) passed 4 targeted tests, executable dyadic witness and numerical predecessor/disabled-root mutant rejection; [full CI](https://github.com/ryancinsight/tyche/actions/runs/47659827646) passed 123 tests and 19 doctests. Other five exact-head workflows passed; root-specific comparative throughput not measured. No release claim.

- Checked correlation candidate (0.6.0): reuse translated mean and scaled rank-one product, rectangular marginal/cross state, fallible atomic update; preserve existing squared-index finalization and screening convention. Independent exact fixture A=1, B=3/4, C=1/2 gives r²=1/3, predecessor emulation approximately 0.453704 in binary32/64. Native red/green, allocation and timing qualification pending; no release closure.

- Checked correlation #200: reviewed head `13dcc29ec91230a7d0b31011d0d2708837b65310`, merged `6cceea04aebc6a67f8372f0fbce64de597a54a55`; [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47666292531/job/146134920202) rejects predecessor index 0.45370370370370355 against exact 1/3; 9 correlation, 3 allocation, 10 statistical-law tests passed. [CI](https://github.com/ryancinsight/tyche/actions/runs/47666293091) 125 tests/19 doctests and all eight exact-head workflows passed. Hosted 524288-row median 144.983647 ms checked vs 15.199163 ms unchecked (9.54x); state 552 vs 456 B. Performance optimization remains open; no release claim.

- External replay migration #201: at `00ab01fa51fd126e90d98dbad7a01418b7c02a3e`, [native job](https://github.com/ryancinsight/tyche/actions/runs/47666560526/job/146135752920) independently resolves registry 0.5.0 (stream 1) and exact checkout path (stream 2) in isolated consumers, passes both integer witnesses and rejects cross-version replay. Locks SHA-256 `503584d5cb04067cb2a69df5c75ffcd75bdc1cc2aff31c6cf3ac34e6832ca3dc` / `bebd63053620de5396dfe00926a555fafde840c41bf8ebe20b2c17722e1e8160`. Fresh integrated-head checks required; candidate is not yet a published 0.6.0. F22 product and adapter handoffs remain open.

- Legacy scalar removal candidate: unchecked `Moments` production file/export removal, migrated laws/allocation/book example, historical pinned performance baseline; native qualification pending. Replay #201 integrated [CI](https://github.com/ryancinsight/tyche/actions/runs/47666738437) and [native replay](https://github.com/ryancinsight/tyche/actions/runs/47666738107/job/146136318419) passed before merge at `addb85000ccf6c9d914e62a9f054f34c544e76de`; not a 0.6.0 registry receipt.

- Legacy scalar retirement #202: reviewed head `bb38eb2edddd4f525d03c1e924547e8743e25885` passed [retirement](https://github.com/ryancinsight/tyche/actions/runs/47679060141/job/146175572496), [full CI](https://github.com/ryancinsight/tyche/actions/runs/47679060400/job/146175573485), and all 13 exact-head workflows before merge `7f6bb53f331f56db1d0527cfa6af0547c9d3520c`. 125 workspace tests, 21 doctests (including both compile-fail export guards), 10 laws, 3 allocation and 4 scalar reference tests passed. Both named milestone tests and the count mutation passed their expected positive/negative outcomes in [statistics qualification](https://github.com/ryancinsight/tyche/actions/runs/47679060117/job/146175572732). Hosted scalar median 8.829331 ms checked versus 3.309648 ms pinned unchecked, 32/24 B; ensemble 7.077856/3.678508 ms, 32/24 B, 524288 rows per batch, nine samples each. Candidate checked performance is comparable to the checked predecessor (8.828717 and 7.048242 ms). No runtime improvement claimed; release and consumer gates remain open.

- F22 adapter replay/reopen candidate #203: independent eight-word seeded oracle across 1/2/4 workers, reversed-index negative control, filesystem reopen and missing-key error; dedicated native three-OS qualification and locked provider graphs pending. See [Atlas handoffs](docs/atlas-v1-handoffs.md). No schema, durability, or product-consumer closure claim.

- F22 adapter #203: exact integrated tree `49bd7f84e71b5ba53a35acf5e463c5e541dcc223` passed [CI](https://github.com/ryancinsight/tyche/actions/runs/47679598150/job/146177301980) (127/127 tests, 21 doctests) and [three-platform adapter qualification](https://github.com/ryancinsight/tyche/actions/runs/47679597606), including Linux reversed-index numerical rejection and restored green. Merged at `d9231aff7572f4568164842d8b19aa8d2285d6ea`. Not full F22 product closure.

- Public mean-only handoff candidate: expose the existing CheckedMean kernel (no new arithmetic or state), for Kwavers calibration summary, ensemble mean variance and history where requiring a representable second moment is incorrect. Four-scalar offset/large-range oracle, transactional invalid/range rejection and allocation/layout checks; native qualification pending. Actual Kwavers migration and release remain open.

Mean-only #204: merged b3bd95a72438423e4e374f34c680399570ff46b6; [native qualification](https://github.com/ryancinsight/tyche/actions/runs/47685323277/job/146195425998) 2/2 tests, predecessor E0432, hosted median 1.633048/5.519626 ms and 24/32 B for mean-only/checked moments (524288 observations, nine measurements). [CI](https://github.com/ryancinsight/tyche/actions/runs/47685323580) and six workflows passed. F22 product rehearsals pinned to this provider: [Helios #253](https://github.com/ryancinsight/helios/pull/253), [CFDrs #624](https://github.com/ryancinsight/CFDrs/pull/624), [Kwavers #1635](https://github.com/ryancinsight/kwavers/pull/1635) (coordinate its existing owner and repin after release). Draft product paths, not accepted handoffs. Core 0.6.0 manifest candidate may not merge until named milestone, incoming/outgoing provider, release and reviewed native gates pass. Merging the version bump automatically triggers trusted publication.

### 0.6.0 candidate review (2026-12-06; not a release receipt)

- Main `b3bd95a72438423e4e374f34c680399570ff46b6` (#204 merged) passed [push CI](https://github.com/ryancinsight/tyche/actions/runs/47689964810/job/146209934538): 129/129 nextest, 21 doctests. The publish job skipped; main remains 0.5.0.
- Draft #205 source `804013ef2768ab6434f6a038f7905ee45e74e163`: [native verification](https://github.com/ryancinsight/tyche/actions/runs/47690258020/job/146210882715) 129/129 nextest, 21 doctests; [archive and publish rehearsal](https://github.com/ryancinsight/tyche/actions/runs/47690257800/job/146210882167) passed, candidate archive SHA-256 `785fc1bc62b611ae8abb5362469cbe9b18c8fce8cd448bd20251f2a59d7ed1be`, external lock SHA-256 `c2c12da5d8353cadb0eb9357cb746b7f571fe41aff6b83b9e2690a3e17a222a4`. These are historical candidate receipts, not the final merge/archive or a registry installation. The aggregate failed on the intentional draft guard; informational SemVer compared with PR base, not the released artifact. The revised qualification workflow runs the shared blocking locked-registry gate, uses a new external Cargo home/target and checks the same consumer lock at the declared Rust 1.95 floor; results pending.
- [Kwavers #1635](https://github.com/ryancinsight/kwavers/pull/1635) source rehearsal head `5880f51ac64eb5082c856db5f96ea20a7cf8416c`: [native](https://github.com/ryancinsight/kwavers/actions/runs/47685463282/job/146195861358) 5 sensitivity + 11 conformal + 15 PINN tests passed, released 0.5.0 predecessor failed the certified variance assertion. Temporary source was Tyche #204 head `16c406e8e262262181ccf6b5359c6190fdbbfe97`, not the release candidate. Full Kwavers gates deliberately fail on draft. [Helios #253](https://github.com/ryancinsight/helios/pull/253) rustfmt correction `c7e73c7c8c3b180b527b4c09b24b4f523b8226b9`; [CFDrs #624](https://github.com/ryancinsight/CFDrs/pull/624) native tests pending. Do not merge consumer drafts until registry install and locked rerun.
- Outstanding: exact final-head registry SemVer, clean archive/MSRV, incoming F01/F04/F11 provider acceptance, product handoffs, remaining correctness and milestone checklist review, installed Atlas hook configuration, final artifact/registry and Atlas revision. Do not mark #205 ready or merge while these prepublication gates are unresolved. No private adapter version change.
