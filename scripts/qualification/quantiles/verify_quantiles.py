#!/usr/bin/env python3
"""Independent quantile qualification for Tyche #221.

This is an oracle, not an implementation of the proposed Rust API. It sorts
samples, evaluates exact fractions, and cross-checks published type 1/type 7
definitions against the installed NumPy implementation. Production Rust uses
selection. No repository package is imported here.

Core fixture probabilities and observations are binary-exact, deliberately
separating estimator semantics from floating-point boundary conventions.
Boundary and extreme cases are recorded separately and never quietly dropped
from the comparison counts.
"""
from __future__ import annotations

import csv
import json
import math
import platform
import random
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def fraction(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def exact_quantiles(values, p):
    """Sorted-order exact arithmetic; returns three rational expectations."""
    y = sorted(fraction(x) for x in values)
    p = fraction(p)
    if not y:
        raise ValueError("empty sample")
    if not 0 <= p <= 1:
        raise ValueError("probability outside [0,1]")
    n = len(y)
    np_exact = n * p
    ceil_np = -(-np_exact.numerator // np_exact.denominator)
    type1 = y[max(0, ceil_np - 1)]
    legacy = y[min(n - 1, np_exact.numerator // np_exact.denominator)]
    h = (n - 1) * p
    j = h.numerator // h.denominator
    g = h - j
    type7 = y[j] if not g else (1 - g) * y[j] + g * y[j + 1]
    return type1, legacy, type7


def json_number(value):
    """Keep non-finite experimental observations valid strict JSON."""
    value = float(value)
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "+Infinity" if value > 0 else "-Infinity"
    return value


def main():
    rng = random.Random(221)
    cases = {
        "four": [1, 2, 3, 4],
        "four_permuted": [4, 1, 3, 2],
        "singleton": [17],
        "two": [-5, 11],
        "odd": [-8, -3, 0, 5, 90],
        "ties": [-3, -3, -3, 0, 4, 4, 11, 11],
        "constant": [7] * 31,
        "asymmetric": [-100, -2, -1, 0, 1, 2, 3, 1000],
    }
    for n in list(range(1, 66)) + [127, 128, 129, 255, 256, 257, 1024]:
        cases[f"seed221_n{n}"] = [Fraction(rng.randrange(-8192, 8193), 16) for _ in range(n)]
    probabilities = [Fraction(i, 64) for i in range(65)]
    rows = []
    comparisons = 0
    for name, data in cases.items():
        a = np.asarray([float(x) for x in data], dtype=np.float64)
        ps = np.asarray([float(p) for p in probabilities], dtype=np.float64)
        got1 = np.quantile(a, ps, method="inverted_cdf")
        got7 = np.quantile(a, ps, method="linear")
        for p, np1, np7 in zip(probabilities, got1, got7, strict=True):
            q1, legacy, q7 = exact_quantiles(data, p)
            assert float(q1) == np1, (name, p, "type1", q1, np1)
            assert float(q7) == np7, (name, p, "type7", q7, np7)
            comparisons += 2
            rows.append((name, ",".join(format(float(x), ".17g") for x in data), p.numerator, p.denominator,
                         format(float(q1), ".17g"), format(float(legacy), ".17g"), format(float(q7), ".17g")))
    with (HERE / "quantile_reference_fixtures.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["case", "samples", "p_numerator", "p_denominator", "type1", "floor_n_legacy", "type7"])
        writer.writerows(rows)

    # Non-binary rationals must not acquire f64 decimal/boundary error.
    rational_rows = []
    for n in [3, 5, 7, 10, 17, 31, 100]:
        data = [Fraction(i * i - 2 * n, 7) for i in range(n)]
        for denominator in [3, 7, 10, 100, (1 << 64) - 1]:
            numerators = [0, 1, denominator // 4, denominator // 2, denominator - 1, denominator]
            for numerator in sorted(set(numerators)):
                p = Fraction(numerator, denominator)
                q1, legacy, q7 = exact_quantiles(data, p)
                rational_rows.append({"n": n, "samples": [str(x) for x in data],
                    "p": str(p), "type1": str(q1), "floor_n_legacy": str(legacy), "type7": str(q7)})
    (HERE / "exact_rational_fixtures.json").write_text(json.dumps(rational_rows, indent=2) + "\n")

    # Record, rather than conflate, exact-rational vs f64 product semantics.
    boundary_rows = []
    boundary_specs = [(4, Fraction(1, 4)), (5, Fraction(1, 5)), (10, Fraction(1, 10)),
                      (20, Fraction(1, 20)), (100, Fraction(1, 100))]
    for n, p_rational in boundary_specs:
        values = list(range(1, n + 1))
        p = float(p_rational)
        for label, fp in [("below", math.nextafter(p, 0.0)), ("at", p), ("above", math.nextafter(p, 1.0))]:
            exact_binary = exact_quantiles(values, Fraction(fp))
            binary_product = n * fp
            numpy1 = float(np.quantile(values, fp, method="inverted_cdf"))
            boundary_rows.append({"n": n, "rational_boundary": str(p_rational), "side": label,
                "p_f64_hex": fp.hex(), "p_f64": fp,
                "f64_product": binary_product, "numpy_type1": numpy1,
                "exact_binary_type1": float(exact_binary[0]),
                "exact_binary_floor_n": float(exact_binary[1]),
                "float_product_floor_n": values[min(n-1, math.floor(binary_product))]})

    maximum = sys.float_info.max
    minimum_subnormal = math.ulp(0.0)
    extreme_rows = []
    for name, values in [
        ("opposite_max", [-maximum, maximum]),
        ("same_max", [maximum, maximum]),
        ("positive_large", [maximum / 2, maximum]),
        ("subnormal", [0.0, minimum_subnormal * 4]),
        ("opposite_subnormal", [-minimum_subnormal * 4, minimum_subnormal * 4]),
    ]:
        for p in [Fraction(0), Fraction(1,4), Fraction(1,2), Fraction(3,4), Fraction(1)]:
            q1, legacy, q7 = exact_quantiles(values, p)
            with np.errstate(all="ignore"):
                numpy7 = float(np.quantile(values, float(p), method="linear"))
            expected = float(q7)
            extreme_rows.append({"case": name, "samples": values, "p": str(p),
                "type1": float(q1), "floor_n_legacy": float(legacy),
                "type7_exact_rounded_f64": expected, "numpy_type7": json_number(numpy7),
                "numpy_matches_exact": numpy7 == expected})

    invalid_rows = []
    for name, values, p in [
        ("empty", [], .5), ("nan_sample", [1., float("nan"), 2.], .5),
        ("positive_inf_sample", [0., float("inf")], .5),
        ("same_inf", [float("inf"), float("inf")], .5),
        ("opposite_inf", [-float("inf"), float("inf")], .5),
        ("nan_probability", [1., 2.], float("nan")),
        ("negative_probability", [1., 2.], -.01),
        ("above_one_probability", [1., 2.], 1.01),
    ]:
        item = {"case": name, "samples": [json_number(x) for x in values], "p": json_number(p)}
        for method in ["inverted_cdf", "linear"]:
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    item[method] = json_number(np.quantile(values, p, method=method))
            except Exception as e:
                item[method] = {"error": type(e).__name__, "message": str(e)}
        invalid_rows.append(item)

    (HERE / "boundary_and_extreme_observations.json").write_text(json.dumps({
        "boundaries": boundary_rows, "extremes": extreme_rows, "invalid_or_nonfinite": invalid_rows
    }, indent=2, allow_nan=False) + "\n")

    summary = {
        "python": platform.python_version(), "numpy": np.__version__,
        "source": "Independent exact Fraction arithmetic and full sorting; NumPy cross-check",
        "ordinary_samples": len(cases), "probabilities_per_sample": len(probabilities),
        "ordinary_fixture_rows": len(rows), "numpy_type1_type7_comparisons": comparisons,
        "ordinary_comparison_failures": 0, "exact_rational_fixture_rows": len(rational_rows),
        "boundary_observations": len(boundary_rows), "extreme_observations": len(extreme_rows),
        "extreme_numpy_differences": sum(not r["numpy_matches_exact"] for r in extreme_rows),
        "nonfinite_and_invalid_observations": len(invalid_rows), "r_executable_available": False,
        "important_limit": "This verifies reference definitions, not the proposed Rust implementation. Rust must consume fixtures separately.",
    }
    (HERE / "reference_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
