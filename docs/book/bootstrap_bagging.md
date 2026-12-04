# Bootstrap and Bagging

Tyche resamples a finite population deterministically and averages models
fitted on the resamples. The provider owns the resample indices, the fit
bookkeeping and the mean. It does not own an interval policy.

## Resampling with replacement

A bootstrap design over a population of `N` observations draws `n` indices
independently and uniformly from `0..N`. One observation is absent from a
resample with probability \((1 - 1/N)^n\), so for \(n = N\) it is present with
probability \(1 - (1 - 1/N)^N\), which tends to \(1 - e^{-1} \approx 0.632\).
Each resample therefore repeats some observations and omits about a third of
the population, and the fitted models differ from replicate to replicate.

Averaging the members is sound for squared error. For member predictions
\(f_1(x), \dots, f_M(x)\) and a target \(y\), convexity of the square gives

\\[
\Big(\tfrac1M \sum_r f_r - y\Big)^2 \le \tfrac1M \sum_r (f_r - y)^2,
\\]

so the bagged squared error never exceeds the members' mean squared error.
If every member has variance \(\sigma^2\) and any two members have correlation
\(\rho\), the variance of the mean is

\\[
\operatorname{Var}\Big(\tfrac1M \sum_r f_r\Big)
  = \sigma^2\Big(\rho + \frac{1-\rho}{M}\Big),
\\]

since the sum has \(M\) variance terms \(\sigma^2\) and \(M(M-1)\) covariance
terms \(\rho\sigma^2\), and dividing by \(M^2\) gives that form. Adding members shrinks only the \((1-\rho)/M\) part.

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

Let \(w\) be a 64-bit word and \(b\) the population size. The reducer forms the
128-bit product \(w b = h \cdot 2^{64} + l\) and returns \(h \in [0, b)\) unless
\(l < t\), where \(t = 2^{64} \bmod b\) (`bound.wrapping_neg() % bound`). A
rejected word retries at the next draw address of the same replicate.

Every index has the same number of accepted words. Write \(2^{64} = Qb + t\).
The words with \(h = k\) have \(l = r_k + jb\) for \(j = 0, 1, \dots\), where
\(r_k = (-k \cdot 2^{64}) \bmod b\), and number
\(\lfloor (2^{64} - 1 - r_k)/b \rfloor + 1 = Q + \lfloor (t - 1 - r_k)/b \rfloor + 1\).
Since \(t < b\), the only word of the class that can have \(l < t\) is \(j = 0\),
and it does exactly when \(r_k < t\). If \(r_k < t\) the class holds \(Q + 1\)
words and one is rejected; if \(r_k \ge t\) it holds \(Q\) words and none is
rejected. Either way \(Q\) words are accepted for every index, so uniformly
distributed words give uniformly distributed indices, with no modulo bias. The rejection
probability of one attempt is \(t / 2^{64} < b / 2^{64}\). For \(b = 8\) it is
zero and for \(b = 9\) it is \(7 / 2^{64}\).

### Replay

The word at an address comes from the `StreamAlgorithm`. `SplitMix64::VERSION`
is the version of Tyche's domain-separated counter schedule, so a recorded
study identifies its resamples by `(seed, SplitMix64::VERSION)`. The bagging
test asserts version one at its replay boundary.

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
`predict` on each retained state and returns their running mean from
`Moments`; it never calls `fit` again, so the fit count equals `members`
after any number of predictions.

### Rounding of the mean

For nonnegative member predictions at most \(L\) and unit roundoff
\(u = \varepsilon/2\), each running-mean step \(m \leftarrow m + (v - m)/k\) rounds
three times (the difference, the quotient, the sum) on quantities at most
\(L\), adding at most \(3uL\), and an earlier error is scaled by \(1 - 1/k \le 1\).
After \(M\) steps the error is at most \(3MuL\). Against a mean computed as one
rounded quotient of an exact sum, add \(uL\): the total is at most
\((3M + 1)uL \le 4Mu L = 2M\varepsilon L\). The bagging test asserts
\(4M\varepsilon L\), twice that, and the example below asserts it for eight
members. With two members the step is \(p_0 + (p_1 - p_0)/2\), exact for the
dyadic predictions of the example, and the comparison is bitwise.

## Failures

`Bagging::fit` returns `BaggingError::PopulationLength` when the observation
count differs from the design's population, `ResampleAllocation` and
`MemberAllocation` when the resample buffer or member storage cannot be
reserved (both are checked before any member fits), and `Model(error)` for
the first member's failure. `BootstrapError` rejects empty or unaddressable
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
