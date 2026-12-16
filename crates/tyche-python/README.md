# Atlas Tyche for Python

The distribution is `atlas-tyche`. Import it as `atlas_tyche`. This is a development build. A wheel bundles the Rust implementation at build time.

From this directory, with Rust 1.95 or newer, Maturin 1.12–1.x and CPython 3.10 or newer, run the following in an isolated environment.

```sh
maturin build --release --locked --out dist
python -m pip install --no-index --find-links dist atlas-tyche
python -m unittest discover -s tests
```

```python
import atlas_tyche as stats

mean, variance, sd = stats.moments([1, 2, 3], ddof=1)
q = stats.quantile([1, 2, 3, 4], 0.75)  # 3.25
median, raw_mad, empirical_iqr = stats.robust_summary([1, 2, 3, 4, 5])
skewness, excess_kurtosis = stats.shape([-1, 1])
r = stats.pearson([1, 2, 4], [3, 6, 12])
radius = stats.conformal_radius(range(9), 0.05)  # positive infinity
draw = stats.bootstrap_indices(8, seed=42, replicate=0)
```

Inputs are finite one-dimensional sequences copied into owned binary64 buffers before Python releases the GIL. The native calls do not mutate caller data. No NumPy dependency, array axes, masking or device transfers are implied. Rust validation failures become ValueError. Python conversion errors retain their native exception types.

- Moments support ddof 0 (population) or 1 (sample). Shape uses population standardized moments. Constant samples have undefined shape and correlation.
- Quantile uses Type 7 with a binary64-rounded rank. The robust summary uses empirical quartiles and raw MAD.
- Split conformal assumes exchangeable calibration and future scores. Alpha is the exact represented binary input. When the corrected rank exceeds the calibration count, the result is unbounded.
- Bootstrap uses Tyche's SplitMix64 counter stream. Keep seed, replicate, population, observation order and software revision for replay.

The nested Cargo workspace isolates the binding lockfile from the Rust providers and their optional integrations. The path dependency resolves to the same Tyche core sources. Use the Atlas verification workflow for platform wheels. Verification does not publish packages.
