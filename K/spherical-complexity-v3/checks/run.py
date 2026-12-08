"""Run every numerical suite in an isolated working copy and verify the fixed-energy tables."""
import csv
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
BASE_GROUPS = ("H", "K", "I")
EXTRA = {
    "O": ("spectral_grid.py --check", "spectral_independent.py", "edge_cert.py", "edge_rational.py", "recheck_physics.py"),
    "P": ("onset_checks.py", "field_check.py", "branches.py", "fixed_cert.py", "fixed_independent.py"),
    "Q": ("audit_check.py", "concentration_check.py", "flag_check.py", "pure_cap.py",
          "lower_cert.py", "lower_independent.py", "lower_obstruction.py", "upper_cert.py", "upper_independent.py",
          "physical_cert.py", "thin.py", "upper_joint.py", "two_sided.py", "bulk_gate.py"),
    "R": ("upper_cert.py", "upper_independent.py", "witness_cert.py", "witness_frame.py", "edge_gradient.py",
          "edge_independent.py", "finite_edge.py", "displaced.py", "displaced_independent.py", "axis_check.py",
          "lower_barrier.py", "lower_projected.py", "lower_check.py", "wider_band.py"),
}
TABLES = {
    "P": (("table.py","bounds.csv"),),
    "Q": (("tables.py","bounds.csv"),("physical.py","physical.csv")),
    "R": (("table.py","bounds.csv"),),
}
LEGACY_TABLES = ("H/numbers/certified-points.csv", "H/edge/limits.csv", "I/phase/boundaries.tsv", "I/phase/parisi-check.tsv")


def call(folder, command, env):
    out = subprocess.run([sys.executable, "-B", *command.split()], cwd=folder, env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if out.returncode:
        raise RuntimeError(f"{folder.name}/{command}\n{out.stdout.decode()}\n{out.stderr.decode()}")
    return out.stdout, out.stderr


def run_group(group, work, env):
    folder = work / group
    heading = [f"[{group}]\n"]
    tasks = ("verify.py",) if group in BASE_GROUPS else EXTRA[group]
    for cmd in tasks:
        stdout, stderr = call(folder, cmd, env)
        heading.extend([f"$ {cmd}\n", stdout.decode(), stderr.decode()])
    for cmd, table in TABLES.get(group, ()):
        stdout, stderr = call(folder, cmd, env)
        if stdout != (folder/table).read_bytes():
            raise ValueError(f"{group}/{cmd} differs from frozen {table}")
        heading.extend([f"$ {cmd} matches {table}\n", stdout.decode(), stderr.decode()])
    return "".join(heading)


def main():
    build = ROOT/"build"
    build.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=build) as tmp:
        stage = Path(tmp)
        work = stage/"checks"
        shutil.copytree(ROOT/"checks", work)
        home = stage/"home"
        home.mkdir()
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   VECLIB_MAXIMUM_THREADS="1", MPLCONFIGDIR=str(stage/"mpl"), XDG_CACHE_HOME=str(home),
                   TMPDIR=str(stage), MKL_NUM_THREADS="1")
        groups = [*BASE_GROUPS,*EXTRA]
        jobs = max(1, min(len(groups), int(env.get("S_REPLAY_JOBS","3"))))
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            pending = {g:pool.submit(run_group,g,work,env) for g in groups}
            logs = []
            for g in groups:
                logs.append(pending[g].result())
                print(f"Verified suite {g}.",flush=True)
        for name in LEGACY_TABLES:
            if (work/name).read_bytes() != (ROOT/"certificates"/Path(name).name).read_bytes():
                raise ValueError(f"Generated {name} differs from the archived v2 certificate")
        call(work/"I/phase","plot.py",env)
        for fig in (work/"I/phase/map.png", ROOT/"figures/phase-map.png"):
            raw=fig.read_bytes()
            assert raw[:8] == b"\x89PNG\r\n\x1a\n" and min(struct.unpack(">II",raw[16:24])) >= 900
        (build/"verification.txt").write_text("\n".join(logs))
        print("Regenerated the H/I tables and phase map, O spectral grid, P/Q/R bounds and Q stationary actions.",flush=True)


if __name__ == "__main__":
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Python assertions must be enabled.")
    main()
