# Sobol Sequences

<!-- generated-figure-start -->
![Figure 2.1 — Sobol Sequences](figures/ch02/fig01_2_sobol_sequences.svg)
*Figure 2.1 — Sobol Sequences*
<!-- generated-figure-end -->

Tyche's Sobol designs are random-access: any sequence index maps to its
point through a bounded bit loop without replaying earlier points, so a
Moirai-parallel study can assign disjoint index blocks to workers and each
worker can draw its points independently. See ADR 0004 for the design
record.

## The kernel

For point index `n`, let `g(n) = n ^ (n >> 1)` be its Gray code and
`v[d][j]` the direction number for dimension `d` and bit `j`. The canonical
kernel evaluates

`x[n][d] = XOR { v[d][j] | bit j of g(n) is set } / 2^32`.

This is the random-access form of the Bratley-Fox recurrence: consecutive
Gray codes differ in exactly one bit, so the XOR changes by a single
direction number just like the sequential recurrence. Direction parameters
come from [Joe and Kuo's D(6) table](https://github.com/joe-kuo/sobol_data),
`new-joe-kuo-6.21201` through row 1,024. The first three coordinates are
unchanged. See the [distribution notice](../../crates/tyche-core/LICENSE-JOE-KUO).

## Fixed designs

`Sobol<PARAMETERS, S>` is an allocation-free, compile-time-dimensional
design supporting `1..=1024` dimensions (`SobolDimensions` enforces this and
reports `SobolDimensionError` otherwise). It is constructed from a validated
`SobolRange` — a contiguous `u32` sequence range — and a compile-time
scramble policy. Ranges that would overflow `u32::MAX` are rejected with
`SobolRangeError`. An origin-aligned, power-of-two prefix
(`is_origin_aligned_power_of_two`) carries the strongest `(t, m, s)` net
balance guarantee.

```rust,ignore
use core::num::NonZeroU32;
use tyche_core::{Design, Sobol, SobolRange, Unscrambled};

let range = SobolRange::new(0, NonZeroU32::new(256).unwrap())?;
let design = Sobol::<3, Unscrambled>::new(range, Unscrambled)?;
let mut point = [0.0; 3];
design.sample_unit_into(7, &mut point)?; // random access: any index
```

## Scrambling

Scrambling is a compile-time policy selected at the design boundary.
`Unscrambled` preserves the canonical points. `DigitalShift<A>` applies one
deterministic base-two digital shift per dimension — an XOR by a fixed
32-bit word derived from a study seed through the counter domain. XOR by a
word is a bijection of dyadic cells at every representable resolution, so it
preserves uniform occupancy when it holds.

`Owen<SplitMix64>` visits all 32 input digits from most to least significant.
A binary tree node is the original prefix with a leading one. The domain
`sobolown` uses index `(zero_based_axis << 32) | node`, draw zero, and
the high counter bit for identity or swap. The sentinel distinguishes
prefix lengths. Siblings see complementary digits and every prefix maps
bijectively at its depth. Thus dyadic boxes of any fixed shape permute,
preserving the net's t parameter. This is a seeded pseudorandom realization.
See [Owen (1995)](https://doi.org/10.1007/978-1-4612-2552-2_19).

Both shifts and nested scrambles admit randomized replicates. Draw a fresh
independent seed per replicate and reuse it for every point in that replicate.
For R independent estimates use their sample standard deviation divided by
sqrt(R) for the standard error of their mean. Individual rows are dependent.
The 32-bit grid can introduce discretization bias for continuous integrals.

## Projection limits

Place important variables early. Even with D(6), the worst centered
discrepancy across the 523,776 coordinate pairs at N=4,096 is 0.00179233
for axes 198 and 938 (one-based). The median is 2.33e-7. This worst pair
improves to 2.71e-5 at N=16,384. A scramble preserves elementary-interval
occupancies up to permutation, so it cannot guarantee good late-axis pairs.
Use application-specific projection tests when selecting the point count.

## Consumer boundaries

Kwavers PINN geometry selects widths 1–3, start one and a digital shift.
Changing any of these would change replay. Kwavers currently requests
`tyche-core` 0.6.0, so adoption requires a separate registry update.
Halton (#266) will need its own prime-base digits and rotation domain.
A Cranley–Patterson rotation cannot in general remove high-base correlation.
These base-two policies apply only to Sobol.

## Runtime dimensions

`RuntimeSobol` exposes the same validated kernel through `SobolDimensions`
when the parameter count is not known at compile time; typed
`RuntimeSampleError` values carry dimension and output failures.

Because Tyche separates designs (`Design::sample_count` and
`sample_unit_into`) from model evaluation, the same design feeds parameter
spaces, ensemble summaries, and the Saltelli sensitivity estimators without
moving model or storage policy into Tyche.

Single points of width 1–3 use a 3 KiB table for the low eight Gray bits.
Wide sampling uses a 128 KiB immutable bit-major table, up to 4 KiB of
integer state per call and caller-owned output. Initialization visits the
active Gray bits. Each additional row costs one direction update per
coordinate plus the scramble. Owen uses 32 counter evaluations per scalar.

## Reproduction

Run in a checkout with SciPy 1.17 and NumPy. The optional all-pairs scan
uses blocked matrix products and can take several minutes.

```sh
cargo test --locked --release -p tyche-core --test main sobol_extended -- --nocapture
cargo run --locked --release -p tyche-core --example sobol_vectors > /tmp/sobol.bin
python3 scripts/sobol_reference.py /tmp/sobol.bin --all-pairs
cargo run --locked --release -p tyche-core --example sobol_profile -- --wide
```
