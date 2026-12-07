"""Synthetic provenance controls; actual registry execution is separate."""
import hashlib
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest

from registry_receipt import REGISTRY, receipt

VERSION = "0.6.0"
NAME = "tyche-core"
SHA = "0123456789abcdef0123456789abcdef01234567"


class RegistryReceiptTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.home = self.root / "cargo"
        cache = self.home / "registry" / "cache" / "fixture"
        cache.mkdir(parents=True)
        self.archive = cache / f"{NAME}-{VERSION}.crate"
        self.lock = self.root / "Cargo.lock"
        self.metadata = self.root / "metadata.json"
        self.write_archive()
        self.write_lock()
        self.write_metadata()

    def write_archive(self, **changes):
        vcs = {"git": {"sha1": SHA}, "path_in_vcs": "crates/tyche-core"}
        vcs.update(changes)
        data = json.dumps(vcs).encode()
        with tarfile.open(self.archive, "w:gz") as tar:
            info = tarfile.TarInfo(f"{NAME}-{VERSION}/.cargo_vcs_info.json")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))

    def write_lock(self, **changes):
        values = {
            "name": NAME,
            "version": VERSION,
            "source": REGISTRY,
            "checksum": hashlib.sha256(self.archive.read_bytes()).hexdigest(),
        }
        values.update(changes)
        self.lock.write_text(
            "version = 4\n\n[[package]]\n"
            + "".join(f"{k} = {json.dumps(v)}\n" for k, v in values.items()),
            encoding="utf-8",
        )

    def write_metadata(self, **changes):
        package = {"name": NAME, "version": VERSION, "source": REGISTRY}
        package.update(changes)
        self.metadata.write_text(
            json.dumps({"packages": [package]}), encoding="utf-8"
        )

    def verify(self):
        return receipt(VERSION, self.home, self.lock, self.metadata)

    def test_valid_receipt(self):
        self.assertEqual(self.verify(), SHA)

    def test_wrong_lock_version(self):
        self.write_lock(version="0.5.0")
        with self.assertRaisesRegex(ValueError, "wrong locked version"):
            self.verify()

    def test_wrong_lock_source(self):
        self.write_lock(source="git+https://example.invalid/tyche")
        with self.assertRaisesRegex(ValueError, "not the crates.io provider"):
            self.verify()

    def test_wrong_resolved_source(self):
        self.write_metadata(source=None)
        with self.assertRaisesRegex(ValueError, "not the exact registry provider"):
            self.verify()

    def test_wrong_resolved_version(self):
        self.write_metadata(version="0.5.0")
        with self.assertRaisesRegex(ValueError, "not the exact registry provider"):
            self.verify()

    def test_duplicate_lock_entries(self):
        with self.lock.open("a", encoding="utf-8") as stream:
            stream.write('\n[[package]]\nname = "tyche-core"\nversion = "0.5.0"\n')
        with self.assertRaisesRegex(ValueError, "one locked Tyche provider"):
            self.verify()

    def test_duplicate_resolved_entries(self):
        metadata = json.loads(self.metadata.read_text(encoding="utf-8"))
        metadata["packages"].append(metadata["packages"][0].copy())
        self.metadata.write_text(json.dumps(metadata), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "one resolved Tyche provider"):
            self.verify()

    def test_checksum_mismatch(self):
        self.write_lock(checksum="0" * 64)
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            self.verify()

    def test_missing_archive(self):
        self.archive.unlink()
        with self.assertRaisesRegex(ValueError, "exactly one freshly cached crate"):
            self.verify()

    def test_duplicate_archive(self):
        duplicate = self.archive.parent.parent / "other" / self.archive.name
        duplicate.parent.mkdir()
        duplicate.write_bytes(self.archive.read_bytes())
        with self.assertRaisesRegex(ValueError, "exactly one freshly cached crate"):
            self.verify()

    def test_dirty_source(self):
        self.write_archive(git={"sha1": SHA, "dirty": True})
        self.write_lock()
        with self.assertRaisesRegex(ValueError, "dirty source archive"):
            self.verify()

    def test_invalid_revision(self):
        self.write_archive(git={"sha1": "not-a-commit"})
        self.write_lock()
        with self.assertRaisesRegex(ValueError, "invalid source revision"):
            self.verify()

    def test_wrong_source_path(self):
        self.write_archive(path_in_vcs="crates/unrelated")
        self.write_lock()
        with self.assertRaisesRegex(ValueError, "unexpected source path"):
            self.verify()


if __name__ == "__main__":
    unittest.main()
