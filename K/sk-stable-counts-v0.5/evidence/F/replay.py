"""Replay each directed calculation and its independent check, then join the bounds."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    'numbers/certify.py',
    'numbers/independent.py',
    'numbers/rayleigh.py',
    'numbers/rayleigh_replay.py',
    'optimizer/quartic.py',
    'optimizer/witness.py',
    'optimizer/replay.py',
    'optimizer/larger.py',
    'optimizer/larger_replay.py',
    'orientation/check.py',
    'orientation/replay.py',
    'orientation/smooth.py',
    'orientation/smooth_replay.py',
    'strict/certify.py',
    'strict/recheck.py',
    'assemble.py',
    'cubic_check.py',
)

if __name__ == '__main__':
    assert __debug__ and len(CHECKS)==17
    for relative_path in CHECKS:
        path = ROOT / relative_path
        run = subprocess.run([sys.executable,'-B',str(path)],cwd=path.parent,
                             text=True,stdout=subprocess.PIPE,check=True)
        # Keep full output for the lower and upper tests, including mutant witnesses.
        print(relative_path,flush=True)
        print(run.stdout,flush=True)
