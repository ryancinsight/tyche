"""Synthetic checkout controls; never actual workstation qualification."""
from pathlib import Path
import subprocess
import tempfile
import unittest

from atlas_preflight import inspect


class PreflightTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        base = Path(self.tmp.name)
        self.root = base / 'tyche'
        self.root.mkdir()
        self.git('init', '-q')
        self.git('config', 'user.name', 'Synthetic fixture')
        self.git('config', 'user.email', 'fixture@example.invalid')
        self.git('config', 'include.path', str(base / 'shared.gitconfig'))
        (base / 'shared.gitconfig').touch()
        hooks = base / 'hooks'
        hooks.mkdir()
        self.hook = hooks / 'pre-push'
        self.hook.write_text('#!/bin/sh\nexit 0\n')
        self.hook.chmod(0o755)
        self.git('config', 'core.hooksPath', str(hooks))
        self.config = base / '.cargo' / 'config.toml'
        self.config.parent.mkdir()
        self.config.write_text('[build]\ntarget-dir = "target"\n')
        self.manifest = self.root / 'crates/tyche-core/Cargo.toml'
        self.manifest.parent.mkdir(parents=True)
        self.manifest.write_text('[[bench]]\nname = "correlation_report"\nharness = false\n')
        self.bench = self.manifest.parent / 'benches/correlation_report.rs'
        self.bench.parent.mkdir()
        self.bench.write_text('fn main() {}\n')
        self.git('add', '.')
        self.git('commit', '-qm', 'fixture')
        self.head = self.git('rev-parse', 'HEAD')

    def git(self, *args):
        return subprocess.check_output(['git', '-C', str(self.root), *args], text=True).strip()

    def test_clean_exact(self):
        self.assertTrue(inspect(self.root, self.head)['preflight_passed'])

    def test_wrong_head(self):
        self.assertFalse(inspect(self.root, '0' * 40)['checks']['exact_head'])

    def test_dirty_tracked(self):
        self.bench.write_text('changed')
        self.assertFalse(inspect(self.root, self.head)['checks']['clean_visible_status'])
        self.assertEqual(self.bench.read_text(), 'changed')

    def test_untracked(self):
        (self.root / 'held.rs').touch()
        self.assertFalse(inspect(self.root, self.head)['checks']['clean_visible_status'])

    def test_missing_hook(self):
        self.hook.unlink()
        self.assertFalse(inspect(self.root, self.head)['checks']['pre_push_executable'])

    def test_invalid_target_config(self):
        self.config.write_text('[build]\ntarget-dir = 3\n')
        self.assertFalse(inspect(self.root, self.head)['checks']['shared_target_config'])

    def test_missing_benchmark(self):
        self.bench.unlink()
        self.assertFalse(inspect(self.root, self.head)['checks']['correlation_benchmark_declared'])

    def test_missing_include(self):
        self.git('config', '--unset', 'include.path')
        self.assertFalse(inspect(self.root, self.head)['checks']['include_path'])


if __name__ == '__main__':
    unittest.main()
