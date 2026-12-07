"""Verify the provenance of a Cargo-resolved crates.io Tyche package.

Run from an isolated consumer after cargo metadata --locked.
Print the archived source revision on stdout; diagnostics go to stderr.
"""
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
import tomllib

REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def receipt(version, cargo_home, lock_path, metadata_path):
    name = "tyche-core"
    with lock_path.open("rb") as stream:
        packages = tomllib.load(stream)["package"]
    locked = [p for p in packages if p["name"] == name]
    require(len(locked) == 1, "expected one locked Tyche provider")
    package = locked[0]
    require(package.get("version") == version, "wrong locked version")
    require(package.get("source") == REGISTRY, "not the crates.io provider")
    resolved = [
        p for p in json.loads(metadata_path.read_text(encoding="utf-8"))["packages"]
        if p["name"] == name
    ]
    require(len(resolved) == 1, "expected one resolved Tyche provider")
    require(
        resolved[0]["version"] == version and resolved[0]["source"] == REGISTRY,
        "resolved package is not the exact registry provider",
    )
    archives = list((cargo_home / "registry" / "cache").glob(f"*/{name}-{version}.crate"))
    require(len(archives) == 1, "expected exactly one freshly cached crate")
    archive = archives[0]
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    require(digest == package.get("checksum"), "registry archive checksum mismatch")
    with tarfile.open(archive, "r:gz") as tar:
        member = tar.extractfile(f"{name}-{version}/.cargo_vcs_info.json")
        require(member is not None, "missing Cargo VCS receipt")
        vcs = json.load(member)
    sha = vcs["git"]["sha1"]
    require(re.fullmatch(r"[0-9a-f]{40}", sha) is not None, "invalid source revision")
    require(not vcs["git"].get("dirty", False), "dirty source archive")
    require(vcs.get("path_in_vcs") == "crates/tyche-core", "unexpected source path")
    print(f"{name} {version} sha256={digest} source={sha}", file=sys.stderr)
    return sha


if __name__ == "__main__":
    version, cargo_home = sys.argv[1:]
    print(receipt(version, Path(cargo_home), Path("Cargo.lock"), Path("metadata.json")))
