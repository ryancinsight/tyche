"""Check scalar replay, independent distribution accuracy and paired timings."""
import hashlib
import random
import statistics
import subprocess
import sys
from pathlib import Path

N = 1_000_000
# tyche-core 0.7.15, SplitMix64, seed=42, first=7, draw=11.
EXPECTED = "41027dc10b15b72255d858615ff10e43adf5187845c6e0dbcaef0a7b8a4a6a54"


def accuracy(data):
    import numpy as np
    from scipy import stats

    for dtype in ("<f4", "<f8"):
        size = 3 * N * np.dtype(dtype).itemsize
        pairs, normal, exp = np.frombuffer(data[:size], dtype).reshape(3, N)
        data = data[size:]
        assert np.array_equal(pairs[::2], normal[: N // 2])
        rho = np.corrcoef(pairs[::2], pairs[1::2])[0, 1]
        print("correlation", dtype, rho)
        assert abs(rho) < 0.008
        for name, sample, law in (("pair", pairs, stats.norm),
                                  ("single", normal, stats.norm),
                                  ("exponential", exp, stats.expon)):
            assert np.isfinite(sample).all()
            ks = stats.kstest(sample, law.cdf, method="asymp").statistic
            tail = (sample > law.ppf(0.999)).sum()
            print("accuracy", dtype, name, "KS", ks, "upper tail", tail)
            assert ks < 0.003 and abs(tail - 1000) < 190
    assert not data


def timings(exe):
    rows = {}
    for line in subprocess.check_output([exe], text=True).splitlines():
        print(line)
        label, i, method, ns = line.split(",")
        assert label == "time" and int(ns) > 0
        rows.setdefault(int(i), {})[int(method)] = int(ns) / N
    assert len(rows) == 54
    median = statistics.median
    # Exclude one warm-up cycle. Resample whole six-order cycles together.
    rng = random.Random(412)
    for name, base, new in (("bulk/direct", 0, 1), ("hermes/direct", 0, 2),
                            ("single/stream", 3, 4), ("exp/stream", 5, 6)):
        x = [rows[i][base] for i in range(6, 54)]
        y = [rows[i][new] for i in range(6, 54)]
        ratios = [b / a for a, b in zip(x, y)]
        cycles = [ratios[i:i+6] for i in range(0, 48, 6)]
        boot = sorted(median(sum(rng.choices(cycles, k=8), [])) for _ in range(5000))
        print("ratio", name, "base_ns", median(x), "new_ns", median(y),
              "paired", median(ratios), "bootstrap95", boot[125], boot[4874])
        # Flag a sustained slowdown on the SIMD path. Keep the legacy
        # comparison's existing 15% budget and print its full interval.
        limit = 1.15 if name == "bulk/direct" else 1.0
        assert boot[125] < limit, name


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    reference = subprocess.check_output([binary, "reference"])
    samples = subprocess.check_output([binary, "samples"])
    digest = hashlib.sha256(samples).hexdigest()
    print("replay", len(samples), digest)
    assert len(samples) == 36 * N and samples == reference and digest == EXPECTED
    if "--scipy" in sys.argv:
        accuracy(samples)
    timings(binary)
