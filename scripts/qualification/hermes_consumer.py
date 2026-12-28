"""Run in the clean archive or registry consumer with its generated lockfile."""
import json
import subprocess

REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"


def providers(*options):
    raw = subprocess.check_output(
        ["cargo", "metadata", "--locked", "--format-version", "1", *options]
    )
    packages = json.loads(raw)["packages"]
    return [p for p in packages if p["name"].startswith("hermes-simd")]


if __name__ == "__main__":
    # Metadata can include weak feature edges (hermes-simd?/std) that
    # Cargo does not actually build. Check the resolved normal build tree.
    for options in ([], ["--features", "tyche-core/std"]):
        tree = subprocess.check_output(
            ["cargo", "tree", "--locked", "--edges", "normal", "--prefix", "none", *options],
            text=True,
        )
        if any(line.startswith("hermes-simd ") for line in tree.splitlines()):
            raise SystemExit("Hermes was enabled without opt-in")
    selected = providers("--features", "simd")
    if sum(p["name"] == "hermes-simd" for p in selected) != 1:
        raise SystemExit("expected one Hermes provider")
    for package in selected:
        print(package["name"], package["version"], package["source"], flush=True)
        if package["source"] != REGISTRY:
            raise SystemExit("unexpected Hermes source")
    subprocess.run(
        ["cargo", "run", "--locked", "--features", "simd", "--example", "hermes_reference"],
        check=True,
    )
