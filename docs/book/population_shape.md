# Population shape statistics

The batch `statistics::sample_shape(&[T])` returns the unadjusted
descriptive population-denominator skewness and **excess** kurtosis:

- g1 = m3 / m2^(3/2)
- g2 = m4 / m2^2 - 3
- mk = sum((x - mean)^k) / n

These are dimensionless descriptive statistics, not bias-corrected sample
estimators. Reflection reverses skewness and leaves kurtosis unchanged.
The normalized calculation subtracts the first observation, divides by the
largest absolute translated observation, reuses `CheckedMoments` for the
mean and second moment, and accumulates the two higher powers with
compensation. The ordinary path takes three linear passes. If the first
translation overflows, the scale scan retries with both subtraction operands
halved; their common factor cancels in normalization. Both paths use O(1)
extra storage, without allocation or input mutation. This is a batch API, not
a mergeable higher-moment stream. A nonzero normalized difference rounded
to zero or rejected checked second-moment arithmetic can still cause a
range error even where exact shape exists. No missing-value
imputation, bias correction or general relative accuracy near zero is claimed.

For [0,0,0,4], exact mean 1, m2=3, m3=6, m4=21, so g1=2/sqrt(3)
and g2=-2/3. For [-2,-1,1,2], m2=5/2, m3=0, m4=17/2, so g1=0
and g2=-41/25. Rational interval propagation for all permutations with
binary32/64 operation error bounded by u*|result| plus half a minimum
subnormal gives a conservative envelope below 1536 eps before reference
conversion; separate binary32/64 emulation gives observed maximum errors
below 3 eps. The native fixed-fixture guard is 128 eps. Neither bound
is asserted for arbitrary samples.

Run `cargo run --locked --release -p tyche-core --example shape_reference`
for an ordinary-range two-pass comparison and nine native timing samples;
the unchecked reference is not numerically equivalent at extreme scales.
