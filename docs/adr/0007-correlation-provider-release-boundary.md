# ADR 0007: Squared-correlation finalization and the provider release boundary

- Status: Proposed
- Date: 2026-12-04
- Class: `[patch]`

## Context

`CorrelationScreening::report` finalizes each index as `C^2/(AB)` from the
centered sums `A`, `B` and covariance `C`. Before the repair (tyche#126, merge
`ddde0f81`) the finalization computed `co_moment * co_moment / denominator`
with `denominator = parameter_sum * response_sum` and clamped it into
`[0, 1]`. Finite nonzero stored moments could therefore report a wrong index
when a product left the ordinary range. For observations `(-s, -s)` and
`(s, s)` all three sums equal `2 s^2`, so the exact index is one;
`CHANGELOG.md` (0.5.0, Fixed) records that the previous quotient reported zero
there. `tests/main/correlation_range.rs` pins the one-valued index at
`s = 2^-40` and `2^40` in binary32, `2^-300` and `2^300` in binary64, and at
the lower edge `2^-75` and `2^-537` where the sums themselves are subnormal.

The repair is contained in release 0.5.0 (`c49c984f`, tag
`tyche-core-v0.5.0`). That release is [major] for a different reason: public
sampling and statistics bounds use Eunomia 0.12, a nominal-type identity change
([ADR 0008](0008-registry-provider-release.md)). The repair adds no public
item and leaves the accumulator layout, observation order and ordinary-range
arithmetic unchanged (`CHANGELOG.md`, 0.5.0), so its own class is [patch].

## Decision

Finalization evaluates `clamp(C^2/(AB), 0, 1)` in the selected scalar
(`squared_correlation`, `correlation.rs`), generic over `RealField` with no
widening and no wrapper type.

- Ordinary range: when both products are finite and at least `T::EPSILON`, the
  direct quotient is kept. These are the operations of the code before the
  repair. Binary32, binary64 and their wrappers have `EPSILON` above the smallest
  normal value, so this path never divides subnormal products.
- Otherwise `A = ma * 2^ea`, `B = mb * 2^eb` and `|C| = mc * 2^ec` are split by
  the provider's `binary_exponent` and `scale_binary`; all mantissas lie in
  `[1, 2)`, so `mc^2` and `ma * mb` lie in `[1, 4)` and the quotient in
  `(1/4, 4)`. The result is `(mc * mc)/(ma * mb)` scaled by
  `2^(2 ec - ea - eb)`. Both signs of `C` give the same index. A zero or
  non-finite sum has no exponent and takes the plain clamped quotient.

Numerical contract. With unit roundoff `u = EPSILON/2`, the three roundings
before the final scaling (two products and the quotient) give relative error
at most `gamma_3 = 3u/(1 - 3u)` against the quotient of the stored moments. The
final scaling is exact for a normal result; a subnormal result adds at most
half a least-subnormal unit of absolute error. This is a forward-error bound,
not a correctly rounded exact quotient: within that bound of a subnormal
rounding midpoint the final bit, and so zero versus nonzero, may fall either
way, and outside it the classification is strict
(`correlation_rounding_tests.rs`). Non-finite or already-overflowed moments
and observation-count overflow are outside the contract; no rejection and no
full-range accumulation is claimed.

## Alternatives

- Compute the index in a wider type and narrow it: rejected as a hidden
  widen-and-narrow fallback that breaks the concrete precision contract.
- Correctly rounded exact-rational quotient: rejected; it needs exact
  products of the full mantissas and a correctly rounded division, while the
  moments are rounded Welford accumulations, so exactness of the last step
  gives no end-to-end guarantee.
- Flush products outside the ordinary range to zero: rejected; the index of
  finite nonzero moments is defined, and the witness above has index one.

## Consequences

- The repair needs no migration; consumers upgrading to 0.5.0 migrate Eunomia
  per ADR 0008.
- The ordinary path performs the operations of the pre-repair code (read from
  `b1c0561` and `correlation.rs`). With both products finite and normal and a
  normal quotient, binary scaling preserves the rounded mantissas even if a
  product is below `EPSILON`; these reports need not change. Where a product
  underflowed or overflowed, the previous quotient could be wrong; the new
  normalized path satisfies the stated bound for admitted stored moments.
  Some reports remain unchanged (for example, exactly zero covariance). With
  a subnormal final quotient, scaling can introduce double rounding; if both
  products are normal the difference from the old result is at most one
  least-subnormal unit, while already-rounded subnormal products can cause
  larger previous errors. The bound is against the quotient of stored
  moments, not against exact real-valued observations.
- A new `RealField` implementor must keep `EPSILON` above its smallest normal
  value or the ordinary path divides subnormal products.
- The status stays Proposed until the owner confirms the provider and consumer
  sequence is qualified (`backlog.md#tyche-adr-0007-accept`).

## Evidence

At the commit adding this record, in `crates/tyche-core`:

- `tests/main/correlation_range.rs`, for `f32`, `f64`, `F32` and `F64`:
  `identical_coordinates_have_unit_index_at_scale_extremes`,
  `subnormal_centered_sums_report_unit_index`,
  `design_indices_are_invariant_under_power_of_two_scaling`,
  `subnormal_products_report_the_exact_rational_index`,
  `subnormal_numerator_reports_the_exact_stored_index`,
  `tiny_indices_keep_their_exact_scale_down_to_subnormals` and
  `degenerate_moments_report_zero_at_scale_extremes`.
- `src/statistics/sensitivity/correlation_rounding_tests.rs`:
  `midpoint_witnesses_stay_within_the_forward_error_envelope` and
  `zero_classification_is_strict_away_from_the_rounding_midpoint` assert the
  `gamma_3` envelope and the strict classification away from the midpoint.
- `benches/correlation_report.rs` times `report` in the ordinary and recovery
  regimes at one and four outputs. Its setup asserts the two regimes report
  equal indices, so the recovery cost measured is that of the same result.

Overturning evidence: a counterexample to the `gamma_3` envelope for an
admitted scalar, a `RealField` implementor with `EPSILON` at or below its
smallest normal value, or a consumer-visible report change at ordinary scale.
