# Checked scalar moments

`statistics::CheckedMoments<T>` is a transparent scalar facade over
`Covariance<T, 1>`. The underlying first-observation origin and checked
centered-product recurrence are shared; the facade owns no extra fields.
It exposes mean, population/sample variance and standard deviation through
the existing static denominator policies.

Unlike legacy `Moments<T>`, updates and merges return typed errors and are
transactional. Empty inputs and singleton sample variance are undefined.
Nonfinite input, count overflow and unrepresentable intermediate arithmetic
are rejected rather than silently ignored. No global missing-data policy
is implied. All values use the same units as the input, except variance and
centered sums, which use squared units. This dimensionless scalar API does
not replace Aequitas dimensional propagation. A subsequent consumer
migration must explicitly handle the changed failure contract; the legacy
infallible API is not removed by this additive slice.

NIST StRD NumAcc1 has exact mean 10,000,002 and sample standard deviation 1.
All six input permutations and a partition merge are covered in all four
Eunomia real scalar types. Run the self-checking comparison with
`cargo run --locked --release -p tyche-core --example checked_moments_reference`.
It reports nine native timings per implementation for an identical alternating
±1 workload and actual state sizes. Hosted measurements are descriptive,
not isolated-machine confidence intervals.

### Integer frequency weights

`update_frequency(value, NonZeroU64)` counts literal repeated observations without looping over their multiplicity. The population and sample denominators count all represented observations. The operation shares the width-one covariance kernel, retains transactional failure, and adds no accumulator fields. Run `cargo run --locked --release -p tyche-core --example statistics_reference` for the certified and analytic milestone fixtures and a compressed-versus-expanded comparison. Native qualification is pending.
