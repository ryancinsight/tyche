# Replay migration at the 0.6.0 boundary

The released registry package `tyche-core = "=0.5.0"` identifies SplitMix64
stream version 1. The 0.6.0 candidate uses stream version 2. Preserve the
recorded version, seed, domain, logical indices and package/source identity.
Do not relabel historical results. Replay a version-1 archive with the
historical provider in an isolated consumer; a version-2 provider must refuse
that archive unless an explicit migration creates a new study identity.
A version-2 archive must likewise be refused by a version-1 provider.

For a new study retain the original metadata as provenance, assign a new
study identity and record the new stream version, exact provider and regenerated
outputs. Compare any changed statistical results rather than claiming bitwise
equivalence. The separate retry coordinate changes rejection paths, not the
initial coordinate word. This does not establish global independence.

## External consumer witness

The fixture `tests/consumer/replay_migration.rs` checks two rejected-first-word
cases with seed `0x54594348455f4247`, bound 2^63+1, index 0, bootstrap draw 1
and categorical draw 0. It requires a 64-bit host. Integer modular arithmetic
with the released draw-step retry and the candidate separate retry step,
followed by exact multiply-high rejection, yields:

| Stream | Bootstrap index | Categorical index |
| --- | ---: | ---: |
| 1 | 1234295021980459391 | 7914428488900295906 |
| 2 | 2750462919795057047 | 2494861941575547588 |

These values are derived independently of the Rust sampler. The workflow
`registry-replay-handoff.yml` creates separate fresh Cargo projects and
separate Cargo homes, records each lock digest and dependency source, checks
both versions against the integer fixture and rejects the opposite version
before sampling. The candidate is a path dependency at the checked-out
revision, not yet an installed 0.6.0 archive. This is one public-core replay
handoff witness; Helios, Kwavers, CFDrs, Moirai and Consus execution/persistence
handoffs remain separately required, and no archive reader/schema is claimed.
Native qualification pending.
