"""Run independent suites on a fresh working copy of the archived inputs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"

# Each named suite is sequential. The suites use disjoint output files.
SUITES = {
    "ground": [
        "E/active-goal/ground-lower/martingale_cert.py 192 114 9",
        "E/active-goal/ground-lower/lower_martingale.py"],
    "contact": [
        "E/map/contact.py", "E/map/alternate.py", "E/map/center/recheck.py"],
    "spectral": [
        "E/active-goal/spectral/verify.py", "E/active-goal/spectral/replay.py",
        "E/active-goal/band-sectors/variance.py", "E/active-goal/sharp-edge/check.py",
        "E/active-goal/sharp-edge/critical_cover.py"],
    "fixed": [
        "E/active-goal/strong-lower-audit/check.py", "E/active-goal/strong-lower-audit/tiles.py",
        "E/active-goal/band-upper/verify.py .75", "E/active-goal/band-upper/replay.py .75",
        "E/active-goal/e758-frame/shape-proof/single.py",
        "E/active-goal/e758-frame/shape-proof/validation.py translated-independent"],
    "upper": [
        "E/active-goal/replica-neighbors/refined_decoder.py",
        "E/active-goal/replica-neighbors/endpoint_replay.py"],
    "revision": ["K/taper.py", "K/depths.py"],
    "directions": ["F/replay.py"],
    "physics": ["G/verify.py", "G/bray/graph_four.py", "G/bray/landau.py"],
}
HEAVY = [
    "E/active-goal/e758-frame/shape-proof/translated_independent_all.py --fresh",
    "E/active-goal/e758-frame/shape-proof/validation.py translated-independent",
]


def replay(deep=False):
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Enable Python assertions.")
    BUILD.mkdir(exist_ok=True)
    output = BUILD / "certificates"
    output.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="replay-", dir=BUILD) as folder:
        evidence = Path(folder) / "evidence"
        shutil.copytree(ROOT / "evidence", evidence)
        shutil.copytree(ROOT / "sections", Path(folder) / "sections")
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MAP_THREADS="3",
                   MPLCONFIGDIR=str(Path(folder) / "matplotlib"),
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        def suite(item):
            name, commands = item
            path = output / (name + ".txt")
            with path.open("w") as log:
                for command in commands:
                    filename, *args = command.split()
                    script = evidence / filename
                    print(f"[{name}] {command}", flush=True)
                    log.write(f"\n[{command}]\n")
                    log.flush()
                    run = subprocess.run([sys.executable, "-B", script.name, *args],
                                         cwd=script.parent, env=env, stdout=log,
                                         stderr=subprocess.STDOUT)
                    if run.returncode:
                        raise RuntimeError(f"Failed: {command}. See {path}.")
            if name == "ground":
                from flint import arb
                match = re.search(r"enclosed contribution 0 1 (\[[^\n]+\])", path.read_text())
                assert match and arb(match[1]) > arb(".76307316")
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(suite, SUITES.items()))
        if deep:
            suite(("endpoint-fresh", HEAVY))
    print("All selected mathematical checks passed.", flush=True)


if __name__ == "__main__":
    replay("--deep" in sys.argv)
