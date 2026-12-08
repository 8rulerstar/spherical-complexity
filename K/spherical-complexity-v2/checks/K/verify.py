"""Replay the ground-profile certificate and its independent numerical counterpart."""
from pathlib import Path
import subprocess
import sys

if not __debug__ or sys.flags.optimize:
    raise RuntimeError("Assertions must be enabled.")
here = Path(__file__).resolve().parent
for name in ("ground_variation.py","ground_independent.py"):
    subprocess.run([sys.executable,"-B",str(here/name)],cwd=here,check=True)
print("Both revision checks passed.",flush=True)
