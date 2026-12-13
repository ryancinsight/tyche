#!/usr/bin/env python3
"""Check native Rust results against independently rounded IEEE references."""
import csv
import json
import math
from pathlib import Path
import struct
import sys

path = Path(sys.argv[1])
summary = {"rows": 0, "bit_exact": 0, "within_two_ulp": 0, "max_ulp": 0,
           "failures": [], "rounded_examples": [], "policy":
           "Rank results exact; interpolation at most two ulps from exact rational rounding; no loss to zero of a representable nonzero reference or spurious nonzero at an exact zero."}

def value(bits, width):
    return struct.unpack(">f" if width == 32 else ">d", bits.to_bytes(width//8, "big"))[0]

def ordered(bits, width):
    sign = 1 << (width-1)
    return sign - (bits & (sign-1)) if bits & sign else sign + bits

with path.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        width = int(row["width"])
        expected, actual = (int(row[k],16) for k in ("expected_bits","actual_bits"))
        x, y = value(expected,width), value(actual,width)
        distance = abs(ordered(actual,width)-ordered(expected,width))
        summary["rows"] += 1
        summary["max_ulp"] = max(summary["max_ulp"],distance)
        exact = x == y
        if exact:
            summary["bit_exact"] += 1
            continue
        rank = "type1" in row["method"] or "floor" in row["method"]
        valid = not rank and math.isfinite(y) and distance <= 2 and x != 0 and y != 0
        detail = dict(row, expected=x, actual=y, ulp_distance=distance)
        if valid:
            summary["within_two_ulp"] += 1
            if len(summary["rounded_examples"]) < 16: summary["rounded_examples"].append(detail)
        else:
            summary["failures"].append(detail)
target = path.with_suffix(".summary.json")
target.write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps({k: v for k,v in summary.items() if k not in ("failures","rounded_examples")},indent=2))
print("failure_count",len(summary["failures"]))
print(json.dumps(summary["failures"][:20],indent=2))
sys.exit(bool(summary["failures"]))
