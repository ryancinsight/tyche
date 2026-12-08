#!/usr/bin/env python3
"""Supplemental audit for Tyche's TYCHE-BENCH-ISOLATED-001 evidence.

Run against the actual shared target directory after the existing benchmark.
This is not a benchmark, a machine-isolation check, or an acceptance receipt.
It leaves the backlog's reciprocal confidence-interval predicate unchanged.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

CASES = {(f"{scalar}_{regime}", f"8x{outputs}")
         for scalar in ("f32", "f64")
         for regime in ("ordinary", "recovery")
         for outputs in (1, 4)}


def finite_positive(value):
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value) and value > 0)


def estimate(value):
    point = value["point_estimate"]
    interval = value["confidence_interval"]
    low, high = interval["lower_bound"], interval["upper_bound"]
    if not all(finite_positive(x) for x in (point, low, high)) or not low <= point <= high:
        raise ValueError("invalid point or confidence interval")
    return point, low, high


def audit(target, baseline="report-isolated"):
    if baseline != "report-isolated":
        raise ValueError("expected the standing report-isolated baseline")
    root = target / "criterion" / "correlation_report"
    files = {p.relative_to(root).parts[:2]: p for p in root.glob(f"*/*/{baseline}/estimates.json")}
    errors = []
    if set(files) != CASES:
        errors.append(f"missing={sorted(CASES - set(files))}; unexpected={sorted(set(files) - CASES)}")
    rows, seen = [], {}
    for case, path in sorted(files.items()):
        try:
            e = json.loads(path.read_text(encoding="utf-8"))
            s = json.loads(path.with_name("sample.json").read_text(encoding="utf-8"))
            median, ml, mh = estimate(e["median"])
            slope, sl, sh = estimate(e["slope"])
            times, iters = s["times"], s["iters"]
            if not isinstance(times, list) or not isinstance(iters, list) or len(times) != 100 or len(iters) != 100:
                raise ValueError("expected 100 timing and iteration samples")
            if not all(finite_positive(x) for x in times + iters):
                raise ValueError("invalid sample value")
            # Canonical numeric content, not file formatting. A duplicate is
            # suspicious; investigate rather than assuming distinct runs.
            key = hashlib.sha256(json.dumps([list(map(float, iters)), list(map(float, times))],
                                             separators=(",", ":")).encode()).hexdigest()
            if key in seen:
                errors.append(f"duplicate samples: {seen[key]} and {case}")
            seen[key] = case
            agrees = sl <= median <= sh and ml <= slope <= mh
            if not agrees:
                errors.append(f"median/slope disagreement: {case}")
            rows.append({"case": "/".join(case), "median_ns": median, "median_ci_ns": [ml, mh],
                         "slope_ns": slope, "slope_ci_ns": [sl, sh], "samples": len(times),
                         "reciprocal_agreement": agrees, "sample_sha256": key})
        except (OSError, ValueError, TypeError, KeyError, OverflowError) as exc:
            errors.append(f"{case}: {exc}")
    return {"expected_cells": len(CASES), "found_cells": len(files),
            "reciprocal_agreement_cells": sum(r["reciprocal_agreement"] for r in rows),
            "rows": rows, "errors": errors,
            "scope": "supplemental file audit only; exact revision, affinity, load, priority, fresh execution and owner review still required"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path, help="actual shared Cargo target directory")
    args = parser.parse_args()
    result = audit(args.target)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 1 if result["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
