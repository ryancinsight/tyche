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

Tyche's draws are independent by construction when \\(N\\) is a power of two.
For other \\(N\\) the reduction below retries a rejected word at the next draw
address, so draw \\(d\\) takes the index of draw \\(d + 1\\) whenever its own word is rejected,
which has probability \\(t / 2^{64}\\) with \\(t = 2^{64} \bmod N < N\\). Each
draw has a uniform marginal, but the joint law of the \\(n\\) indices is not
the product law: build \\(Z_i\\) from the word \\(W_i\\) of draw \\(i\\) when it is
accepted and from a fresh independent word stream otherwise. The \\(Z_i\\) are
independent and uniform, and they equal Tyche's indices unless some of the
\\(n\\) first words is rejected, so the total variation distance between the two
laws is at most \\(n t / 2^{64} < nN / 2^{64}\\). For \\(N = n = 10^6\\) this is
below \\(6 \cdot 10^{-8}\\). The cruder bound \\(nN / 2^{64}\\) reaches 1 at
\\(N = n = 2^{32}\\), where it says nothing, and \\(n t / 2^{64}\\) itself says
nothing once \\(t\\) is large: \\(N = n = 3 \cdot 2^{31}\\) has \\(t = 2^{32}\\) and
gives 1.5. The coupling is large for \\(N = 2^{63} + 1\\), where
\\(t = 2^{63} - 1\\) and about half of all words are rejected. The absence probability above is the
independent-draw figure: exact for power-of-two \\(N\\), and otherwise within
\\(n t / 2^{64}\\) of it.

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
draws a fresh word after a rejection; Tyche retries at the next draw address
of the same replicate, which is the coupling described above.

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
N, n, r)`. The bagging test asserts version one at its replay boundary.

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

Assume binary64 arithmetic with round-to-nearest and no overflow or
underflow, so each operation returns its exact result times \\((1 + \delta)\\)
with \\(|\delta| \le u = \varepsilon/2\\) (the standard computational model of
van de Geijn and Myers, Subsubsection 6.2.3.2, which states the bound with
\\(\varepsilon\\); half of it follows because round-to-nearest errs by at most
half a unit in the last place, which is at most \\(\varepsilon/2\\) of the
magnitude).

The running mean updates \\(m_k = m_{k-1} + (v_k - m_{k-1})/k\\) in three roundings:
\\(d_k = \mathrm{fl}(v_k - m_{k-1})\\), \\(q_k = \mathrm{fl}(d_k/k)\\), \\(m_k = \mathrm{fl}(m_{k-1} + q_k)\\).
Let \\(m^\ast_k\\) be the exact mean of the first \\(k\\) predictions, which obeys
the same recurrence without rounding, and \\(e_k = m_k - m^\ast_k\\). Let \\(L\\)
bound the magnitude of the predictions and of every real number the recurrence
forms: \\(m_{k-1}\\), \\(v_k - m_{k-1}\\) and the sum \\(X_k = m_{k-1} + (v_k - m_{k-1})(1 + \theta)/k\\) before its
last rounding, where \\(1 + \theta = (1 + \delta_1)(1 + \delta_2)\\) and
\\(|\theta| \le 2u + u^2\\). Then \\(m_k = X_k(1 + \delta_3)\\) and

\\[
e_k = \Big(1 - \tfrac1k\Big) e_{k-1} + \frac{(v_k - m_{k-1})\theta}{k} + \delta_3 X_k.
\\]

The first step is exact (\\(d_1 = v_1\\), \\(q_1 = v_1\\), \\(m_1 = v_1\\)), so \\(e_1 = 0\\).
For \\(k \ge 2\\), \\(0 \le 1 - 1/k \le 1\\) and \\((2 + u)/k \le 1 + u/2\\) give
\\(|e_k| \le |e_{k-1}| + (2 + u/2)uL\\), hence \\(|e_M| \le (M - 1)(2 + u/2)uL\\).
A reference mean formed as one rounded quotient of an exact sum adds at most
\\(uL\\). The total is at most
\\((2M - 1 + (M - 1)u/2)uL \le 2MuL = M\varepsilon L\\), because
\\((M - 1)u/2 \le 1\\) for every \\(M \le 2^{52}\\). The example asserts exactly this
bound for eight members. With two members the step is \\(p_0 + (p_1 - p_0)/2\\),
and the predictions are multiples of \\(1/8\\) that are at most 9, so the difference, the
halving and the sum are exact; the reference is an exact dyadic quotient, so
the comparison is bitwise.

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
