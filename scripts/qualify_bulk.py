"""Compare replay bytes, thread-local allocations and matched release timings."""

import csv
import hashlib
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

binary = Path(os.environ.get("CARGO_TARGET_DIR", "target")) / "release" / "examples" / (
    "bulk_reference.exe" if os.name == "nt" else "bulk_reference"
)
print(platform.platform(), platform.machine(), flush=True)
# SHA-256 over little-endian output. Separate stdout from diagnostic text on
# Windows. The Rust allocator probe excludes this Python validation process.
for mode, size, expected in [
    ("samples32", 8_000_000, "cddb4451b6b8f4a6a34696666fd149976790d436d2d9a8e84af1b47b3375f640"),
    ("samples", 96_000_000, "e23a8268e93b5a802152dd4f558a58a335fba5a84308fae62a9da86b55f483cf"),
]:
    data = subprocess.check_output([binary, mode])
    digest = hashlib.sha256(data).hexdigest()
    print(mode, len(data), digest, flush=True)
    if (len(data), digest) != (size, expected):
        raise SystemExit(f"{mode} replay mismatch")
    if mode == "samples" and "--scipy" in sys.argv:
        subprocess.run([sys.executable, "scripts/check_bulk.py"], input=data, check=True)
    del data

measurements = subprocess.check_output([binary], text=True)
print(measurements, end="")
rounds = [{} for _ in range(18)]
for run, method, ns in csv.reader(measurements.splitlines()):
    rounds[int(run)][method] = float(ns)
if len(rounds[0]) != 14 or any(row.keys() != rounds[0].keys() for row in rounds):
    raise SystemExit("incomplete timing data")
steady = rounds[3:]
for method in sorted(steady[0]):
    values = [row[method] for row in steady]
    print(f"{method} median={statistics.median(values):.4f} ns/sample best5={min(values[:5]):.4f}")
for method, baseline in [("box_pair", "direct_pair"), ("box_single", "direct_single"),
                         ("zig_normal", "direct_pair"), ("zig_exp", "inv_exp")]:
    ratio = statistics.median(row[method] / row[baseline] for row in steady)
    print(f"{method}/{baseline} median paired time ratio={ratio:.5f}")
    # Replay-compatible loops have the same work per variate. Leave a margin
    # for scheduler noise, but never allow a sustained slowdown of 15% or more.
    if ratio >= (1.15 if method.startswith("box") else 1.0):
        raise SystemExit(f"runtime regression in {method}")
