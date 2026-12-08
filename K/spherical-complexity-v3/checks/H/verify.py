"""Replay the interval certificates and their independent evaluations from H/."""
from pathlib import Path
import importlib.metadata
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    "numbers/certify.py",
    "numbers/independent.py",
    "kac/extrema.py",
    "ground/certify_ground.py",
    "ground/independent_ground.py",
    "existence/indices.py",
    "edge/limits.py",
)

def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    for package in ("python-flint", "mpmath", "scipy"):
        print(package, importlib.metadata.version(package), flush=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    for relative in CHECKS:
        path = ROOT / relative
        print(f"\n[{relative}]", flush=True)
        subprocess.run([sys.executable, "-B", str(path)], cwd=path.parent,
                       env=env, check=True)

    # In this open interval above the actual ground, the exponent of the
    # spectrally restricted expectation is still positive.
    sys.path.insert(0, str(ROOT / "numbers"))
    import certify
    import independent
    upper = certify.Model(6, ".7").optimum("1.6872", True)[1]
    assert certify.A("0.00006917507") < upper < certify.A("0.00006917508")
    direct = independent.evaluate(1.6872, 6, .7, True)
    assert abs(direct - float(upper.mid())) < 1e-11
    print("\nE=1.6872 upper", upper.str(25), "independent", repr(direct))
    print("All seven checks and the above-ground comparison passed.")

if __name__ == "__main__":
    main()
