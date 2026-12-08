"""Replay in this directory's build/ tree, independently of the H and I workspaces."""
import argparse
import csv
from decimal import Decimal
import hashlib
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
GROUPS = {"H": "All seven checks and the above-ground comparison passed.",
          "K": "Both revision checks passed.",
          "I": "All 14 checks passed."}
TABLES = ("H/numbers/certified-points.csv", "H/edge/limits.csv",
          "I/phase/boundaries.tsv", "I/phase/parisi-check.tsv")


def verify_hashes():
    manifest = (ROOT / "SHA256SUMS").read_text().splitlines()
    entries = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        path = ROOT / name
        if not path.is_relative_to(ROOT) or ".." in Path(name).parts or name in entries:
            raise ValueError(f"Invalid manifest entry: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Hash mismatch: {name}")
        entries.add(name)
    must_include = {"spherical-complexity.tex", "spherical-complexity.pdf",
                    "reproduce.sh", "reproduce.py", "checks/H/verify.py", "checks/I/verify.py", "checks/K/verify.py"}
    if not must_include <= entries:
        raise ValueError("The manuscript or a replay entry point is missing from the manifest.")
    print(f"{len(entries)} archived SHA-256 hashes verified.", flush=True)


def check_displayed_bounds(table, transcript):
    """Compare every printed decimal in the main table to a regenerated ball midpoint."""
    precision = Decimal("0.000000000001")
    def rounded(midpoint):
        return Decimal(midpoint).quantize(precision)

    with table.open(newline="") as f:
        upper = {(row["depth"], row["class"]): rounded(row["spectral_upper_exponent"][1:].split()[0])
                 for row in csv.DictReader(f)}
    pattern = r"^all critical (1\.\d+) lower \[([0-9.]+) "
    lower = {e: rounded(x) for e, x in re.findall(pattern, transcript, re.MULTILINE)}
    depths = ("1.60", "1.63", "1.66")
    assert set(lower) == set(depths)
    tex = (ROOT / "spherical-complexity.tex").read_text()
    for energy in depths:
        matching = [line for line in tex.splitlines() if line.startswith(energy + "&")]
        assert len(matching) == 1, energy
        printed = [Decimal(x) for x in matching[0].split("\\")[0].split("&")[1:]]
        max_lower = lower[energy] if energy == "1.66" else upper[energy, "maximum"]
        assert printed == [lower[energy], upper[energy, "critical"], max_lower,
                           upper[energy, "maximum"]], (energy, printed)


def replay():
    log_path = BUILD / "verification.txt"
    with TemporaryDirectory(dir=BUILD) as folder, log_path.open("w") as log:
        stage = Path(folder)
        for group, last_line in GROUPS.items():
            print(f"Checking suite {group} ...", flush=True)
            source = ROOT / "checks" / group
            target = stage / group
            shutil.copytree(source, target)
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLCONFIGDIR=str(stage / "mpl"))
            if not __debug__ or env.get("PYTHONOPTIMIZE", ""):
                raise RuntimeError("Python assertions must be enabled.")
            run = subprocess.run([sys.executable, "-B", "verify.py"], cwd=target,
                                 env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 text=True)
            log.write(f"[{group}]\n{run.stdout}\n")
            log.flush()
            if run.returncode or last_line not in run.stdout.splitlines():
                raise RuntimeError(f"{group} verification failed. See {log_path}.")
            print(last_line, flush=True)
        for name in TABLES:
            path = stage / name
            assert path.is_file() and len(path.read_text().splitlines()) > 1, name
            shutil.copyfile(path, BUILD / "tables" / path.name)
        check_displayed_bounds(stage / TABLES[0], run.stdout)
        log.write("All 12 printed bounds in the manuscript match the regenerated values at the displayed precision.\n")
        figure = stage / "I" / "phase" / "plot.py"
        subprocess.run([sys.executable, "-B", str(figure)], cwd=figure.parent, env=env, check=True)
        regenerated = figure.with_name("map.png")
        archived = ROOT / "figures" / "phase-map.png"
        for path in (regenerated, archived):
            png = path.read_bytes()
            assert png[:8] == b"\x89PNG\r\n\x1a\n" and min(struct.unpack(">II", png[16:24])) >= 900
        shutil.copyfile(regenerated, BUILD / "phase-map.png")
        log.write("Regenerated the four calculation tables and the phase figure.\n")


def build_pdf():
    main = "spherical-complexity.tex"
    env = dict(os.environ, SOURCE_DATE_EPOCH="1796688000", FORCE_SOURCE_DATE="1", TZ="UTC")
    if shutil.which("tectonic"):
        cache = Path(env.get("TECTONIC_CACHE_DIR", BUILD / "tex-cache"))
        cache.mkdir(exist_ok=True)
        env["TECTONIC_CACHE_DIR"] = str(cache)
        args = ["tectonic", "--untrusted", "--keep-logs", "-o", str(BUILD), main]
        # Prefer an offline build when all resources have already been obtained.
        cached = subprocess.run(args[:1] + ["--only-cached"] + args[1:], cwd=ROOT, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if cached.returncode:
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    elif shutil.which("pdflatex"):
        args = ["pdflatex", "-no-shell-escape", "-halt-on-error", "-interaction=batchmode",
                f"-output-directory={BUILD}", main]
        for _ in range(3):
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    else:
        raise RuntimeError("Install Tectonic or TeX Live with pdflatex to build the PDF.")
    log = (BUILD / "spherical-complexity.log").read_text(errors="replace")
    if "undefined references" in log or "undefined citations" in log or "Overfull \\hbox" in log:
        raise RuntimeError("Inspect unresolved references or a line overflow in the TeX log.")
    pdf = BUILD / "spherical-complexity.pdf"
    assert pdf.read_bytes().startswith(b"%PDF")
    print(f"Built {pdf.relative_to(ROOT)}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checks-only", action="store_true")
    args = parser.parse_args()
    BUILD.mkdir(exist_ok=True)
    (BUILD / "tables").mkdir(exist_ok=True)
    verify_hashes()
    replay()
    if not args.checks_only:
        build_pdf()
