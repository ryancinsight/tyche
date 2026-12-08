"""Read-only preflight for the actual Atlas checkout; not an acceptance receipt."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tomllib


def inspect(root: Path, expected: str) -> dict:
    root = root.resolve()

    def git(*args: str) -> str | None:
        result = subprocess.run(
            ['git', '--no-optional-locks', '-C', str(root), *args],
            text=True, capture_output=True, check=False,
        )
        return result.stdout.rstrip('\n') if result.returncode == 0 else None

    head = git('rev-parse', 'HEAD')
    top = git('rev-parse', '--show-toplevel')
    dirty = git('status', '--porcelain=v1', '--untracked-files=all')
    include = git('config', '--get', 'include.path')
    hooks = git('config', '--path', '--get', 'core.hooksPath')
    hook = root / hooks / 'pre-push' if hooks else None
    config = root.parent / '.cargo' / 'config.toml'
    target_lines = []
    target = None
    try:
        source = config.read_text(encoding='utf-8')
        target_lines = [line for line in source.splitlines() if line.startswith('target-dir')]
        target = tomllib.loads(source).get('build', {}).get('target-dir')
    except (OSError, ValueError, AttributeError):
        pass
    bench = False
    try:
        manifest = tomllib.loads((root / 'crates/tyche-core/Cargo.toml').read_text(encoding='utf-8'))
        bench = any(item.get('name') == 'correlation_report' and item.get('harness') is False
                    for item in manifest.get('bench', [])) and (root / 'crates/tyche-core/benches/correlation_report.rs').is_file()
    except (OSError, ValueError, AttributeError):
        pass
    checks = {
        'checkout_root': top is not None and Path(top).resolve() == root,
        'exact_head': head == expected,
        'clean_visible_status': dirty == '',
        'include_path': bool(include),
        'pre_push_executable': hook is not None and hook.is_file() and os.access(hook, os.X_OK),
        'shared_target_config': len(target_lines) == 1 and isinstance(target, str) and bool(target),
        'correlation_benchmark_declared': bench,
    }
    return {'root': str(root), 'head': head, 'expected': expected, 'status': dirty,
            'include_path': include, 'hooks_path': hooks, 'target_config': str(config),
            'target_lines': target_lines, 'target_dir': target, 'checks': checks,
            'preflight_passed': all(checks.values()),
            'limitations': 'Not proof of actual workstation identity, effective Cargo overrides, ignored files, shell -x on Windows, isolation, timing or owner acceptance.'}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout', type=Path)
    parser.add_argument('expected_head', help='full 40-character lowercase Git commit SHA')
    args = parser.parse_args()
    if not re.fullmatch('[0-9a-f]{40}', args.expected_head):
        parser.error('expected_head must be a full lowercase commit SHA')
    report = inspect(args.checkout, args.expected_head)
    print(json.dumps(report, indent=2))
    return 0 if report['preflight_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
