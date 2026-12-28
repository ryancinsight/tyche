# Tyche

Tyche is the Atlas owner for reproducible uncertainty studies. Phase 0
provides validated parameter spaces, deterministic random-access Latin
hypercube and Sobol designs, fixed and runtime dimension selection,
deterministic bootstrap resampling with caller-owned output, retained-state
bagging over those resamples, and
uniform and weighted finite-distribution sampling, support-checked discrete
importance ratios, index-addressed ensemble execution, online moments,
correlation screening, finite-sample split-conformal calibration, and provider
adapters for Moirai and Consus.

**Planned expansion:** [statistics, inference and uncertainty propagation to v1.0.0](docs/statistics-uq-v1.md) · [release checklist](docs/checklist.md). The roadmap describes proposed capabilities, not the currently exported API.

## Boundary

Tyche owns study identity, seed and replay laws, sampling designs, ensemble
statistics, domain-neutral sensitivity, calibration, and logical artifact
keys. Moirai owns scheduling and runtime lifecycle. Consus owns stores,
formats, compression, and durability. Domain packages own their physics and
model semantics.

Tyche's merged consumer integrations delegate provider-owned uncertainty work:
Helios uses `StandardNormal`, CFDrs uses Tyche's const-width Latin-hypercube
designs, and Kwavers uses Tyche for conformal calibration, moments, correlation
screening, fixed collocation designs, and Sobol generation. Kwavers retains
measure-correct geometry and physics mappings; Moirai retains scheduling and
runtime lifecycle. The integration records are [tracked in the gap audit].

[tracked in the gap audit]: gap_audit.md

## Distribution

`tyche-core` is the only publishable workspace package. The Consus and Moirai
adapters and the facade are build-time integration packages with
`publish = false`; they remain private until their external dependency
contracts and release authority are established (planned for 0.8.3 in
[the 1.0 roadmap](docs/roadmap-1.0.md)). The release pipeline is
package-generic for publishable packages: a manifest version bump merged to
`main` publishes through the `crates-io` GitHub environment and crates.io
Trusted Publishing (Atlas ADR 0068). The example selects a published compatible core
from crates.io. The alias keeps the same import as the Git example below.

```toml
tyche = { package = "tyche-core", version = "0.7.15" }
```

Consumers requiring the private integration facade select its Git source
instead. The package name is `tyche-uncertainty` and the import is `tyche`;
the facade is not a registry release.

```toml
tyche = { package = "tyche-uncertainty", git = "https://github.com/ryancinsight/tyche.git", rev = "4e480ae8ddd0e01b07f1de3eecc78a49356d9773" }
```

Select a reviewed revision for each integration and qualify the resolved
Moirai and Consus dependency graph. Generate a fresh lockfile and run
`cargo check --locked` in a clean consumer outside the workspace. The
registry receipt for the core is recorded in [gap_audit.md](gap_audit.md).

## Example

```rust
use core::num::NonZeroU32;
use tyche::{
    Ensemble, LatinHypercube, Parameter, ParameterSpace, PopulationVariance,
    Seed, SplitMix64, Study,
};

let space = ParameterSpace::new([
    Parameter::borrowed("flow", 1.0_f64, 3.0).expect("valid"),
    Parameter::borrowed("pressure", 10.0, 20.0).expect("valid"),
])
.expect("unique");
let design = LatinHypercube::<2, SplitMix64>::new(
    Seed::new(0x5459_4348_45),
    NonZeroU32::new(64).expect("positive"),
);
let study = Study::borrowed("pump sweep", space, design).expect("named");
let responses: Vec<_> = (0..study.sample_count())
    .map(|index| {
        let sample = study.sample(index).expect("valid");
        sample.values()[0] * sample.values()[1]
    })
    .collect();
let moments = Ensemble::new(&responses).moments().expect("non-empty");
assert!(moments.variance::<PopulationVariance>().expect("defined") >= 0.0);
```

## Architecture

```text
crates/
├── tyche-core/
│   └── src/
│       ├── design/       # Cow metadata and const-width spaces
│       ├── sampling/     # typed streams and fixed/runtime designs
│       ├── study/        # named specifications and fixed arrays
│       ├── ensemble/     # GAT model seam, trainable bagging, borrowed views
│       ├── statistics/   # Welford/Chan and screening
│       └── uncertainty/  # conformal calibration
├── tyche-moirai/         # borrowed scoped execution
├── tyche-consus/         # validated Store adaptation
└── tyche/                # curated public facade
```

`tyche-core` is `no_std + alloc` and has no runtime or persistence dependency.
`Parameter`, `Study`, and `ArtifactKey` use `Cow<str>` for one borrowed/owned
API. Discrete mass tables use `Cow<[T]>`, retaining borrowed inputs without
normalization copies while accepting owned storage through the same contract.
Numeric widths are const generics. `StudyModel::Response<'a>` is a GAT;
the statically dispatched reducer consumes it before its borrow ends. Designs,
models, reducers, scalar precision, variance policy, and Moirai chunk width
monomorphize without algorithm-path vtables.

`Bootstrap` stores only validated population/resample sizes and a zero-sized
algorithm policy; its random-access indices use the shared exact
multiply-high reducer and its fill path allocates nothing after construction.
`Bagging` fits one `TrainableModel` per replicate of its `Bootstrap` and
replays under the stream algorithm's `VERSION` (`SplitMix64::VERSION`);
`BaggedModel::predict` returns the mean of the retained members' predictions
and never refits ([ADR 0009](docs/adr/0009-retained-state-trainable-models.md)).
`SplitMix64`, typed `Counter` domains, `StandardNormal`,
`PopulationVariance`, and `SampleVariance` are zero-sized. Stream algorithm
selection has no default: the type and nonzero version identify the bitwise
replay contract. Native `f32` and `f64` unit conversion avoids hidden
widen/narrow arithmetic. The Latin hypercube stores `O(PARAMETERS)`
coefficients instead of an `O(SAMPLES × PARAMETERS)` matrix. Repeated core
sampling and statistics allocate nothing. Fixed and runtime Sobol designs
share one const-generic kernel; a row-major runtime fill validates and
dispatches once without nested point storage. Public design failures remain
typed across `Study` and the Moirai adapter; see [ADR 0002], [ADR 0003], and
[ADR 0004].

## Bulk distribution sampling

Use the Git facade revision above or tyche-core 0.7.15 or later for this
example. A lockfile selecting 0.7.14 predates these bulk methods.

A stream fixes the seed and draw, then advances the sample coordinate.
Keep the algorithm, precision, distribution parameters and first address
alongside the seed when persisting a run.

```rust
use tyche::{Gamma, Seed, SplitMix64, StandardNormal, StreamExhausted};

fn fill(out: &mut [f64]) -> Result<(), StreamExhausted> {
    let seed = Seed::new(42);
    type N = StandardNormal<f64, SplitMix64>;
    // Use N::stream for the original Box–Muller at() sequence.
    let mut fast = N::ziggurat_stream(seed, 0, 7);
    for chunk in out.chunks_mut(257) {
        fast.fill_slice(chunk)?;
    }
    let gamma = Gamma::new(2.5, 1.75).expect("valid shape and scale");
    let mut other = [0.0; 13];
    gamma.stream::<SplitMix64>(seed, 0, 7).fill_slice(&mut other)?;
    Ok(())
}
```

| Constructor | Value at each address |
| --- | --- |
| `StandardNormal::stream` | Original `at` |
| `StandardNormal::pair_stream` | Original `pair_at`, one complete array per address |
| `StandardNormal::ziggurat_stream`, `Exponential::ziggurat_stream` | Explicit `ziggurat_at` with separate domains |
| `Uniform`, `Exponential`, `Gamma`, `Beta`, `ChiSquared`, `StudentT` via `stream::<A>` | `sample_at::<A>` on the validated law |
| `Categorical`, `WeightedCategorical`, `DiscreteImportance` via `stream(seed, first)` | Original two-argument `at` |

Each fill preflights the range. Empty fills always succeed. A nonempty
fill crossing the final address returns `StreamExhausted` and changes
neither destination nor cursor. Rejection consumes only the current
address's retry coordinate. Both Ziggurat tables are shared read-only
constants generated offline. The new continuous laws use binary64
arithmetic and round to the output precision. Uniform inversion takes
its input from the native unit grid. Rounding can produce endpoints or
infinities for extreme parameters. Existing Box–Muller arithmetic and
the version 2 counter schedule are unchanged.

For release measurements and independent SciPy checks, run

```sh
cargo run --locked --release -p tyche-core --example bulk_reference
cargo run --locked --release -p tyche-core --example bulk_reference -- samples | python3 scripts/check_bulk.py
```

### Optional SIMD sampling

With `tyche-core` 0.7.16 or later, enable the `hermes` feature to select
the shared Hermes kernels explicitly. Existing stream methods keep their
original algorithms. The default build does not include Hermes.

```toml
tyche-core = { version = "0.7.16", features = ["hermes"] }
```

```rust
use tyche_core::{HermesSampler, Seed, SplitMix64, StandardNormal};
let mut pairs = [[0.0; 2]; 257];
let seed = Seed::new(42);
HermesSampler::<f64, SplitMix64>::fill_pairs(seed, 7, 11, &mut pairs).unwrap();
assert_eq!(pairs[0][0].to_bits(), StandardNormal::<f64, SplitMix64>::at(seed, 7, 11).to_bits());
```

Each pair uses one address. Advance the first index by the number of
pairs written to continue on another slice. Use `fill_normal` for one
normal per address and `fill_exponential` for inverse sampling. Both
precisions use caller storage and fixed-size scratch arrays. With
`default-features = false`, Hermes uses compile-time target features
and its scalar fallback. Keep `std` enabled for runtime detection.

## Mathematical evidence

For sample count `n`, each dimension uses stride `a` coprime to `n` and offset
`b`. The affine map `pi(i)=a*i+b (mod n)` is a permutation, hence
`x_i=(pi(i)+u_i)/n`, `0<=u_i<1`, places one point in every stratum.
Counter-addressed jitter depends only on `(seed,index,dimension)`, so Moirai
scheduling cannot change inputs or output slots.

Typed domains separate LHS stride, offset, jitter, and normal transform words.
The explicit Mix13 schedule is pinned by raw-word, native-unit, normal, and LHS
known-answer vectors. ADR 0003 proves equal-coordinate domain separation and
records the controlled Criterion comparison against the untyped schedule.

Sobol point `n` is the XOR of direction numbers selected by the set bits of
its Gray code. Consecutive Gray codes toggle the same direction selected by the
sequential recurrence, proving random-access equivalence. Origin-aligned
power-of-two prefixes stratify every one-dimensional dyadic projection; a
fixed digital shift permutes those strata. ADR 0004 states the proof limits,
exact vectors, differential oracle, memory contract, and controlled benchmark.

For a nonzero category count `s`, categorical sampling multiplies a uniform
`u64` word `x` by `s`, rejects when the product's low half lies below
`2^64 mod s`, and returns the high half. The accepted source-space cardinality
is divisible by `s`, so every category has the same number of preimages. The
counter retry coordinate is a permutation of all `u64` words, so rejection
terminates for each address. Stream version 2 advances retries by a separate
odd step, not the next draw coordinate (ADR 0003). The finite lattice
qualification does not imply global injectivity or independent outputs.
Version 1 archives must use the released v1 provider for bitwise replay.

Weighted sampling returns the first category whose cumulative mass exceeds
the native-precision uniform threshold. In ideal real arithmetic the interval
length is exactly the category mass; the implementation states the finite
`f32`/`f64` unit-grid quantization rather than widening silently. For target
`p`, proposal `q`, and response `f`, the enforced support law gives
`E_q[f(I) p_I/q_I] = sum_i p_i f_i`. [ADR 0005] records the reference theorems,
proof obligations, finite-precision limit, and executable evidence.

Welford's recurrence stores the mean and centered sum. Population variance
divides by `n`; sample variance divides by `n-1`. The required zero-sized policy
makes singleton sample variance a typed error instead of `NaN`.

Squared Pearson screening lies in `[0,1]` by Cauchy-Schwarz and is deliberately
not called Sobol; finalization normalizes by powers of two when the direct
moment products would lose range. Split-conformal calibration uses corrected rank
`ceil((n+1)(1-alpha))`, capped at `n`. Rank arithmetic remains in the score
scalar's native precision; already sorted scores use an allocation-free
borrowed calibration path.

Proofs and consequences are owned by the boundary and algorithm ADRs,
beginning with [ADR 0001](docs/adr/0001-reproducible-study-boundary.md).

[ADR 0002]: docs/adr/0002-typed-design-errors.md
[ADR 0003]: docs/adr/0003-domain-separated-counter-schedule.md
[ADR 0004]: docs/adr/0004-random-access-sobol.md
[ADR 0005]: docs/adr/0005-discrete-importance-sampling.md

## Verification

```text
cargo fmt --all -- --check
cargo check -p tyche-core --no-default-features
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo nextest run --workspace --all-features
cargo test --doc --workspace --all-features
cargo doc --workspace --no-deps --all-features
cargo run -p tyche-uncertainty --example reproducible_study
cargo bench -p tyche-core --bench counter_sampling -- --test
```

Every command above is a `verify` job step in
[`ci.yml`](.github/workflows/ci.yml), verbatim. The final line is the
single-iteration bench smoke; drop `-- --test` for a timing run. The separate
`supply-chain` job runs `cargo deny check` through the pinned
`EmbarkStudios/cargo-deny-action`.

## Roadmap

1. Existing consumer integration is delivered: merged [Helios PR 10] replaces
   its normal generator, merged [CFDrs PR 299] replaces its LHS, merged
   [Kwavers PR 298] replaces its conformal, moment, and mislabeled sensitivity
   implementations, and merged [Kwavers PR 304] replaces fixed collocation LHS
   and Sobol generation. Geometry mappings remain Kwavers-owned.
2. Migrate Kwavers percentile-mean index generation to Tyche's deterministic
   bootstrap contract. Percentile interpolation remains Kwavers-owned. Ensemble
   bagging can adopt provider resampling through `TrainableModel` and `Bagging`;
   this repository records no consumer migration to them.
3. Multi-output Morris and Saltelli reports and the trainable-model seam for
   ensemble bagging are delivered in `tyche-core`.
4. Add a versioned Consus study schema with manifest-last logical completeness.
   Crash durability waits for a Consus transaction capability.

See [`gap_audit.md`](gap_audit.md) and [`backlog.md`](backlog.md).

[Helios PR 10]: https://github.com/ryancinsight/helios/pull/10
[CFDrs PR 299]: https://github.com/ryancinsight/CFDrs/pull/299
[Kwavers PR 298]: https://github.com/ryancinsight/kwavers/pull/298
[Kwavers PR 304]: https://github.com/ryancinsight/kwavers/pull/304
