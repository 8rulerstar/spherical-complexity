"""Replay the I certificates and independent checks without writing into H."""
import importlib.metadata
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    'pairs/certify.py', 'pairs/contact.py', 'pairs/independent.py',
    'pairs/maxima_branch.py', 'pairs/positive_range.py', 'pairs/branch_independent.py',
    'quenched/direct_check.py', 'quenched/smear_check.py',
    'maxima/certify.py', 'maxima/independent.py', 'maxima/shallow.py',
    'phase/certify.py', 'phase/independent.py', 'phase/check_ode.py',
)

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    for package in ('python-flint', 'mpmath', 'scipy', 'numpy'):
        print(package, importlib.metadata.version(package), flush=True)
    for relative in CHECKS:
        path=ROOT/relative
        print(f'\n[{relative}]',flush=True)
        subprocess.run([sys.executable,'-B',str(path)],cwd=path.parent,check=True)
    print(f'\nAll {len(CHECKS)} checks passed.',flush=True)

if __name__=='__main__':
    main()
