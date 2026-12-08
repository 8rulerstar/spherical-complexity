"""Verify the distributed manuscript, replay the checks, then typeset the revision."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from replay_calculations import replay

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"


def verify_hashes():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        rel = Path(name)
        if rel.is_absolute() or ".." in rel.parts or name in seen:
            raise ValueError(f"Invalid manifest entry {name}")
        if hashlib.sha256((ROOT / rel).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Hash mismatch for {name}")
        seen.add(name)
    required = {"sk-stable-counts.tex", "sk-stable-counts.pdf", "sections/cubic.tex",
                "sections/bounds-physics.tex", "published-to-v0.5.diff", "replay_calculations.py",
                "evidence/F/replay.py", "evidence/G/verify.py", "evidence/K/depths.py",
                "evidence/K/taper.py"}
    assert required <= seen
    print(f"Verified {len(seen)} file hashes.", flush=True)


def build_pdf():
    env = dict(os.environ, SOURCE_DATE_EPOCH="1796688000", TZ="UTC", FORCE_SOURCE_DATE="1")
    BUILD.mkdir(exist_ok=True)
    if shutil.which("tectonic"):
        # External cache hints can point to an already-populated distribution.
        # Without a hint all on-demand resources stay in the local build tree.
        cache = Path(env.get("TECTONIC_CACHE_DIR", BUILD / "tex-cache"))
        cache.mkdir(exist_ok=True)
        env["TECTONIC_CACHE_DIR"] = str(cache.absolute())
        args = ["tectonic", "--untrusted", "--keep-logs", "-o", str(BUILD), "sk-stable-counts.tex"]
        attempt = subprocess.run(args[:1] + ["--only-cached"] + args[1:], cwd=ROOT,
                                 env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if attempt.returncode:
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    elif shutil.which("pdflatex"):
        args = ["pdflatex", "-halt-on-error", "-no-shell-escape", "-interaction=batchmode",
                f"-output-directory={BUILD}", "sk-stable-counts.tex"]
        for _ in range(3):
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    else:
        raise RuntimeError("Building the PDF requires Tectonic or pdflatex.")
    log = (BUILD / "sk-stable-counts.log").read_text(errors="replace")
    assert all(x not in log for x in ("undefined references", "undefined citations", "Overfull \\hbox"))
    assert (BUILD / "sk-stable-counts.pdf").read_bytes().startswith(b"%PDF")
    print("Built build/sk-stable-counts.pdf.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deep", action="store_true",
                        help="Regenerate the translated high-energy cover before its ledger check.")
    parser.add_argument("--checks-only", action="store_true")
    args = parser.parse_args()
    verify_hashes()
    replay(args.deep)
    if not args.checks_only:
        build_pdf()
