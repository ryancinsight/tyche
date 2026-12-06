# Bootstrap and Bagging

Tyche resamples a finite population deterministically and averages models
fitted on the resamples. The provider owns the resample indices, the fit
bookkeeping and the mean. It does not own an interval policy. Sources are
listed in [References](#references); each locator below names a section or
numbered result that was read for this chapter.

## Resampling with replacement

A bootstrap design over a population of \\(N\\) observations draws \\(n\\)
indices uniformly from \\(0..N\\). If the draws are independent, one
observation is absent from a resample with probability \\((1 - 1/N)^n\\), so for
\\(n = N\\) it is present with probability \\(1 - (1 - 1/N)^N\\), which tends to
\\(1 - e^{-1} \approx 0.632\\) (Efron and Tibshirani 1997, Section 2, p. 551;
Breiman 1994, Section 6.3). Each resample therefore repeats some observations
and omits about a third of the population (\\(e^{-1} \approx 0.368\\)), and the
fitted models differ from replicate to replicate.

The independent-draw calculation above is a mathematical reference, not a
proof of independence of a deterministic counter stream. Stream version 2
uses an explicit retry coordinate instead of consuming the next logical
draw's initial word. The finite lattice acceptance regions and known-answer
witnesses in [ADR 0003](../adr/0003-domain-separated-counter-schedule.md)
qualify the specified separation; they do not establish global injectivity
or exact joint independence. For a uniformly distributed initial word,
the rejected fraction is `(2^64 mod N) / 2^64`. The subsequent deterministic
retry sequence does not on its own prove exact marginal probabilities.
Version 1 coupled retries to adjacent draws and must not be used as the
replay identity of version 2 outputs.

Averaging the members is sound for squared error. For member predictions
\\(f_1(x), \dots, f_M(x)\\) and a target \\(y\\), convexity of the square gives

\\[
\Big(\tfrac1M \sum_r f_r - y\Big)^2 \le \tfrac1M \sum_r (f_r - y)^2,
\\]

so the bagged squared error never exceeds the members' mean squared error;
Breiman (1994, Section 4) derives the same inequality for the aggregated
predictor from \\((\mathrm{E}Z)^2 \le \mathrm{E}Z^2\\) and notes that the gain
depends on how unstable the members are. The variance form below is derived
here. If every member has variance \\(\sigma^2\\) and any two members have
correlation \\(\rho\\), the variance of the mean is

\\[
\operatorname{Var}\Big(\tfrac1M \sum_r f_r\Big)
  = \sigma^2\Big(\rho + \frac{1-\rho}{M}\Big),
\\]

since the sum has \\(M\\) variance terms \\(\sigma^2\\) and \\(M(M-1)\\) covariance
terms \\(\rho\sigma^2\\), and dividing by \\(M^2\\) gives that form. Adding members
shrinks only the \\((1-\rho)/M\\) part.

## The address of a draw

`Bootstrap::<A>::new(population, resample)` validates both sizes. Draw `d` of
replicate `r` under a `Seed` is the pure function `Bootstrap::at(seed, r, d)`:
a counter word at address `(seed, r, d)` reduced to `0..N`. No mutable
generator exists, so addresses can be evaluated in any order, repeated, or
split across workers. `fill_into(seed, r, &mut buffer)` writes the whole
resample into a caller-owned slice of exactly `resample_size` entries,
allocates nothing, and returns `BootstrapError::OutputLength` without
touching the slice when the length is wrong.

### Exact reduction

Let \\(w\\) be a 64-bit word and \\(b\\) the population size. The reducer forms the
128-bit product \\(w b = h \cdot 2^{64} + l\\) and returns \\(h \in [0, b)\\) unless
\\(l < t\\), where \\(t = 2^{64} \bmod b\\) (`bound.wrapping_neg() % bound`). This is
Algorithm 5 of Lemire (2019, Section 4), whose Lemma 4.1 states that exactly
\\(\lfloor 2^{64}/b \rfloor\\) words with \\(l \ge t\\) map to each index. Lemire
draws a fresh independent word after a rejection; Tyche version 2 advances
its explicit retry coordinate at the same logical draw address.

The count follows directly. Write \\(2^{64} = Qb + t\\). The words with \\(h = k\\)
have \\(l = r_k + jb\\) for \\(j = 0, 1, \dots\\), where
\\(r_k = (-k \cdot 2^{64}) \bmod b\\), and number
\\(\lfloor (2^{64} - 1 - r_k)/b \rfloor + 1 = Q + \lfloor (t - 1 - r_k)/b \rfloor + 1\\).
Since \\(t < b\\), the only word of the class that can have \\(l < t\\) is \\(j = 0\\),
and it does exactly when \\(r_k < t\\). If \\(r_k < t\\) the class holds \\(Q + 1\\)
words and one is rejected; if \\(r_k \ge t\\) it holds \\(Q\\) words and none is
rejected. Either way \\(Q\\) words are accepted for every index, so uniformly
distributed words give uniformly distributed indices, with no modulo bias. The
rejection probability of one attempt is \\(t / 2^{64} < b / 2^{64}\\). For
\\(b = 8\\) it is zero and for \\(b = 9\\) it is \\(7 / 2^{64}\\).

### Replay

The word at an address comes from the `StreamAlgorithm`. `SplitMix64::VERSION`
is the version of Tyche's domain-separated counter schedule, so a recorded
study identifies the resample of replicate `r` by `(seed, SplitMix64::VERSION,
N, n, r)`. The bagging test asserts version two at its replay boundary. Keep the old
version attached to archived results; re-executing under version two is a
new replay identity.

## Bagging and retained state

`TrainableModel<T>` has four associated types and two methods. `fit` reads the
observations selected by a resample and returns a `Fitted` value. `predict`
reads only that value and an input. The implementor holds hyperparameters,
and the trained state is returned, not stored in the model, so the caller
owns it.

`Bagging::new(design, members).fit(&model, seed, &observations)` fits one
model per replicate `0..members`, calling `Bootstrap::fill_into` into one
reused buffer, and returns a `BaggedModel` that keeps every `Fitted` in
replicate order (`fitted_members`). `BaggedModel::predict` calls the model's
`predict` on each retained state and returns their checked mean using the translated mean step shared by covariance;
it never calls `fit` again, so the fit count equals `members`
after any number of predictions.

### Rounding of the mean

The checked accumulator keeps the first prediction as an origin and
updates the relative mean. With origin o and current offset m, the next
offset is m + ((v - o) - m) / k in exact arithmetic. This is the same
translation and mean step used by the covariance kernel; no centered
products are formed when only the mean is requested.

At o = 1/epsilon the scalar spacing is one. For predictions
[o, o+1, o+1, o+1], the exact mean is o+3/4, rounded to o+1.
The absolute-mean predecessor loses each fractional increment and returns
o. The four-scalar regression uses this independently derived witness.
The mean of [0, 1e200] is representable in binary64 even though its
centered sum of squares is not. The mean-only implementation must accept
this case. The existing eight-member reference and 24-epsilon production
perturbation retain their original fixed-fixture guards; the former
absolute-mean recurrence proof is not a general error bound for this
changed operation order. Floating-point rounding, origin difference
overflow and extreme offset arithmetic remain limitations.

## Failures

`Bagging::fit` returns `BaggingError::PopulationLength` when the observation
count differs from the design's population, `ResampleAllocation` and
`MemberAllocation` when the resample buffer or member storage cannot be
reserved (both are checked before any member fits), and `Model(error)` for
the first member's failure. `BaggedModel::predict` now returns
`BaggingPredictionError::Model(error)` for a member failure or
`Aggregation(error)` for checked arithmetic failure, in replicate order.
No failed prediction is silently skipped. `BootstrapError` rejects empty or unaddressable
sizes and a wrong output length.

## What the provider does not own

A bagged prediction is one number, the mean over the members. A percentile,
a standard-error estimate or an interval from the member spread is a policy
about the study, and the caller applies it to `fitted_members` and the
predictions it derives from them. Execution of the fits across workers
belongs to Moirai and persistence of the fitted states to Consus.

The runnable example fits mean-of-resample models, replays every resample
address through an independent integer sum, and checks the retained states,
the fit count and the bagged mean:

- [Example: Bagging](examples/bagging.md)

## References

- B. Efron and R. Tibshirani, "Improvements on Cross-Validation: The .632+
  Bootstrap Method", Journal of the American Statistical Association 92(438),
  1997, pp. 548-560. Section 2, p. 551: the probability that an observation
  appears in a bootstrap sample is \\(1 - (1 - 1/n)^n \approx .632\\).
- L. Breiman, "Bagging Predictors", Technical Report No. 421, Department of
  Statistics, University of California, Berkeley, September 1994. Section 4:
  the aggregated predictor and the inequality \\((\mathrm{E}Z)^2 \le
  \mathrm{E}Z^2\\); Section 6.3: the fraction \\(1 - 1/e \approx .632\\) of
  distinct observations in a bootstrap sample.
- D. Lemire, "Fast Random Integer Generation in an Interval", ACM Transactions
  on Modeling and Computer Simulation 29(1), 2019 (arXiv:1805.10941v4).
  Section 4: Lemma 4.1 and Algorithm 5.
- R. van de Geijn and M. Myers, "Advanced Linear Algebra: Foundations to
  Frontiers", Chapter 6, Subsubsection 6.2.3.2, "Standard Computational Model
  (SCM)", <https://www.cs.utexas.edu/~flame/laff/alaff/chapter06-stability-model-of-floating-point-computation.html>.
