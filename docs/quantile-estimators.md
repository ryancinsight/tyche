# Explicit quantile estimators

Tyche owns the estimator formulas and exact rational rank calculation. A consumer
chooses the estimator by name and continues to own image masking, missing-data
policy, physical units, and acquisition-specific interpretation.

## The estimators are different statistical contracts

For sorted observations `x[0..n]` and `p` on the unit interval:

| API | Definition | Quartiles of `[1,2,3,4]` |
| --- | --- | --- |
| `empirical_quantile` | Hyndman–Fan type 1: `x[max(ceil(n*p)-1,0)]` | `1, 2, 3` |
| `floor_rank_quantile` | Legacy RITK: `x[min(floor(n*p),n-1)]` | `2, 3, 4` |
| `linear_quantile` | Hyndman–Fan type 7: interpolate at `(n-1)*p` | `1.75, 2.5, 3.25` |
| `median` | Middle observation or midpoint of the middle pair | `2.5` |

All three quantile estimators return the minimum at zero and maximum at one.
The legacy floor rank is not NumPy's `lower` or `higher`: those are variants of
type 7 based on `(n-1)*p`. The methods intentionally remain distinct. In
particular, inverse-CDF and conformal coverage calculations must not silently
inherit interpolated type-7 estimates.

Primary definitions:

- [R's `quantile` manual](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/quantile.html),
  types 1 and 7. R's floating `fuzz` policy is not applied to exact rational ranks.
- [NumPy's `quantile` manual](https://numpy.org/doc/stable/reference/generated/numpy.quantile.html),
  `inverted_cdf` and `linear`, including its separate discontinuous variants.
- Hyndman and Fan, *Sample Quantiles in Statistical Packages* (1996),
  [DOI:10.1080/00031305.1996.10473566](https://doi.org/10.1080/00031305.1996.10473566).

## Exact probabilities and floating settings

`EmpiricalProbability::new(numerator, NonZeroU64)` retains a rational probability.
Integer products and quotient/remainder rank calculations use `u128`. For a
64-bit count and 64-bit numerator, their product fits `u128`; indices are
bounded by the supplied nonempty sample length. `1/10` is an exact tenth, and a
probability just above `1/2` remains above it even if binary64 would round it to
one half. `floor_rank_index(NonZeroUsize)` exposes the same rank rule without
restricting the observations to floating values or prescribing a NaN policy.
This permits consumers to retain ordered integers and typed physical quantities.

`UnitProbability::new(fraction)` validates a finite binary64 fraction in `[0,1]`.
`UnitProbability::from_percent(percent)` validates `[0,100]` before dividing by
100. The names make a percent/fraction mistake observable at the boundary.
`linear_quantile(UnitProbability)` deliberately uses the binary64 product
`(n-1)*p` for its rank; it does not quantize dynamic settings to a fixed decimal or rational grid.
Its interpolation is evaluated in binary64, then rounded once into the sample's
scalar type. This prevents a tiny floating probability from being rounded to
zero in binary32 before multiplication by a large observation.

Exact rank arithmetic does not imply arbitrary-precision interpolation. The
rational interpolation path evaluates every scalar format in binary64 (exact for
binary64 and its wrapper, a widening for binary32) and rounds the result into
the sample type. This prevents narrowing a coefficient first from magnifying its rounding
error near cancellation. Above the smallest normal binade, interpolation
between endpoints of opposite signs, the only ones that can cancel, never
forms `l·c + u·r` from a rounded endpoint sum or difference (tyche #224); it
goes through Eunomia's correctly rounded two-product sum
(`RealElement::fused_product_sum`). The binary64 result is:

- correctly rounded for a power-of-two denominator when either weight has at
  most 53 significant bits, which covers every binary64 probability
  (`l·c/d + u·r/d`, or `anchor + w·(other - anchor)` with the exact weight, is
  rounded once);
- within one unit in the last place, with the sign of a near-zero result kept,
  for any other denominator below 2^53 (the exact numerator is rounded once,
  divided, and corrected by the division remainder and the numerator's
  rounding error);
- otherwise evaluated with one correctly rounded weight: near an endpoint the smaller
  rational remainder, near the midpoint the exact signed difference between
  the two rational weights, so rounding both near-half weights to one half
  cannot erase a representable cancellation residual.

Endpoints of one sign cannot cancel and use one fused multiply-add from the
nearer endpoint, within two units in the last place. binary32 samples are
evaluated in binary64 and rounded once more into binary32.

In and below the smallest normal binade, rational interpolation uses
exact signed integer multiples of the smallest subnormal and an `i128` weighted
sum. Integer quotient/remainder arithmetic decides rounding ties before the
single conversion back to a float. Floating interpolation reuses this exact
rounding path using its already-rounded binary64 weight's significand and
power-of-two denominator, including denominators larger than `u64`; the
floating rank convention is unchanged.
This prevents a double-rounded zero when
the exact result lies just above half the smallest subnormal. Finite endpoints
are never combined through an overflowing difference
without a bounded alternative. Small observations are normalized by powers of
two before interpolation so that subnormal increments are not prematurely lost.
A half probability uses the existing conventional midpoint rule. The returned
value remains within its adjacent observations; universal correctly rounded
interpolation is not claimed.

## Compatibility with 0.6.1

The published `linear_fraction(f64)` remains available. It retains its exact
binary-rational rank when the reduced denominator fits `u64`, and its rounded
binary64 rank fallback for smaller probabilities. This differs deliberately from
`linear_quantile(UnitProbability)`, which always specifies a rounded binary64
rank. Both use the corrected interpolation routines. Callers must select the
intended contract explicitly rather than relying on the two APIs to be aliases.

The published `floor_quantiles_in_place` delegates to the checked selection
view. The rational `upper_tail_index` and `binary_upper_tail_index` are retained
for upper-tail coverage calculations, including Helios DVHs. This release does
not change their rank contracts.

## Sorted samples and selection

`SortedSample::new` validates nonempty, finite, nondecreasing data in O(n) time.
The caller sorts when appropriate. Queries reuse that validation, take O(1)
time, allocate nothing, and do not mutate the data. The existing MAD query is
O(n) without a deviation buffer. Construct one validated view and reuse it for
multiple quantiles; validating a whole image for every query is avoidable work.

`SelectionSample::new` validates a mutable sample once, before any mutation.
Its named query methods partition only enough to select the requested order
statistics. They do not fully sort or allocate. A single query is O(n); k
separate queries are O(k*n). `floor_rank_quantiles([p0, p1, ...])` returns a
fixed-size array in request order and reuses the remaining suffix while ranks
increase. Duplicate ranks reuse the selected value. A decreasing request
restarts selection, preserving correctness for arbitrary request order. The
three image quartiles therefore retain RITK's shrinking-suffix path.

Both validated sample types reject empty and nonfinite input with `OrderError`.
A failed mutable construction leaves the slice untouched. The provider never
silently filters observations. A caller whose established policy is to exclude
nonfinite data may do so before constructing the view. A caller whose IEEE total
order is intentional can use the pure rank API instead. Mutable selection does
not guarantee tie order, including the relative order of signed zeros.

## Qualification

`quantile_reference` provides analytical `[1,2,3,4]` witnesses, exact large
rational boundary cases, all four supported scalar implementations, selection
versus an independent full sort, duplicate and decreasing batched requests,
allocation measurement, validation-before-mutation checks, endpoint and
subnormal cases, and floating-settings scale validation. The existing empirical
rank, median, MAD, and inference tests remain in place. The order-statistics
workflow runs both test modules and retains the empirical-rank mutation gate.

The repository also contains an executable Rust probe and Python reference
qualification under `scripts/qualification/quantiles/`. Those artifacts compare
normal-range type 1 and type 7 results with pinned NumPy and independently
compute rational/bit-pattern expectations, rather than accepting a production
implementation's own output as its oracle. Extreme cases use exact rational
expectations because a reference package can itself overflow an intermediate.


### Run the independent qualification

From the workspace root on Linux or macOS, using Python 3.11 or newer:

```bash
quantile_env="${TMPDIR:-/tmp}/tyche-quantile-python"
python3 -m venv "$quantile_env"
"$quantile_env/bin/python" -m pip install "numpy==2.3.5"
"$quantile_env/bin/python" scripts/qualification/quantiles/verify_quantiles.py
"$quantile_env/bin/python" scripts/qualification/quantiles/bit_pattern_oracles.py
cargo run --locked -p tyche-core --example quantile_reference -- scripts/qualification/quantiles "${TMPDIR:-/tmp}/tyche-quantile-results.tsv"
"$quantile_env/bin/python" scripts/qualification/quantiles/check_native_results.py "${TMPDIR:-/tmp}/tyche-quantile-results.tsv"
```

The workflow runs these same generators and the native public-API consumer.
Generated fixtures and JSON summaries are ignored by Git. The normal-range
fixtures use binary-exact inputs and probabilities and compare NumPy 2.3.5's
`inverted_cdf` and `linear` estimators with independent rational calculations.
The separate bit-pattern fixtures round reference results directly from exact
fractions to binary32/binary64, avoiding a reference double-rounding error.
The result checker requires exact rank results and at most two ULPs for each
interpolation fixture, rejects nonfinite output, and rejects losing an expected
nonzero to zero (or introducing a nonzero at an exact zero). That fixture gate
is a qualification tolerance, not a universal numerical error guarantee.
`linear_quantile(UnitProbability)` is checked against its declared rounded binary64 rank,
while exact rational requests are checked against their exact probabilities.
