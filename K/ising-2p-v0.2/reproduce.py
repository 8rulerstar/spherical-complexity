"""Verify the package, rerun the short computations, check the long certificate logs, build the PDF.

Usage (from the package root, normally through ./reproduce.sh):
  python3 reproduce.py                 hashes, short reruns, archived-log checks, PDF
  python3 reproduce.py --checks-only   the same without the PDF
  python3 reproduce.py --list          list every job with its expected running time
  python3 reproduce.py --run NAME ...  rerun named jobs (short or long) and compare with the archive

The interpreter is the one running this file. Set PYTHON in reproduce.sh to choose it.
Jobs that need mpmath or sympy use PYTHON_MP if it is set (default: the same interpreter).
Every job runs in a temporary copy of evidence/ with BLAS limited to one thread,
one job at a time. Nothing in evidence/ is modified.
"""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
MAIN = "ising-2p"

# Short jobs: rerun by default. (name, working dir under evidence/, script and args,
# archived log under evidence/, comparison mode, approximate time).
# Mode "same": identical after removing timing fields. Mode "grep:<regex>": the
# rerun output must contain a line matching the regex (used where the archived
# log records a different but equivalent run). Mode "tiny": identical after also
# replacing every number of absolute value below 1e-12 (rounding residuals) by a token.
SHORT = [
    ("spectral-identity", "spectral", "ident_check.py", "spectral/ident_check.log", "same", "5 s"),
    ("spectral-cubic", "spectral", "cubic.py", "spectral/cubic.log", "same", "30 s"),
    ("pair-checks", "theorem-T", "calc/checks.py", "theorem-T/logs/checks.log", "same", "1 min"),
    ("goe-covariance", "theorem-T", "calc/dep_cov.py", "theorem-T/logs/dep_cov.log", "tiny", "5 s"),
    ("cubic-coefficient", "quenched-above", "calc/cubic_coef.py", "quenched-above/logs/cubic_coef.log", "same", "1 min"),
    ("cubic-closed-form", "quenched-above", "calc/cubic_closed.py", "quenched-above/logs/cubic_closed.log", "same", "10 s"),
    ("cubic-dKdc", "quenched-above", "calc/cubic_dKdc.py", "quenched-above/logs/cubic_dKdc.log", "same", "30 s"),
    ("c1-gaps", "c-near-1", "-W ignore calc/v4_check.py", "c-near-1/logs/v4_check.log", "same", "1 min"),
    ("cert-094-near", "certify-even/calc", "cert_near.py -0.55 2e-3 0.3", "certify-even/logs/cert_near.log", "same", "40 s"),
    ("cert-093-origin", "odd-p-trunc/calc/cont", "cn3.py 1.175 1e-5 0.3", "odd-p-trunc/logs/cont_near_p3.log", "same", "30 s"),
    ("cert-093-far-neg", "odd-p-trunc/calc/cont", "cf3.py 0.68 0.6813437317601978 7 0.29 -1 neg",
     "odd-p-trunc/logs/cont_far_neg.log", "same", "10 s"),
    ("cert-093-far-pos", "odd-p-trunc/calc/cont", "cf3.py 0.68 0.6813437317601978 7 0.12 1 pos",
     "odd-p-trunc/logs/cont_far_pos.log", "same", "15 s"),
    ("cert-093-hump-strip0", "odd-p-trunc/calc/cont", "ct3.py 0.68,0.6803437317601978 0.125 1.5 0.001 cn3_qA_fine.npy",
     "odd-p-trunc/logs/cont_trunc_hump_s0_mb_repro.log", "same", "25 s"),
    ("explicit-c-cover", "explicit-c/calc", "check_far_cover.py", "explicit-c/logs/check_far_cover.log", "same", "1 s"),
    ("explicit-c-Et-half", "explicit-c/calc", "check_Et_half.py", "explicit-c/logs/check_Et_half.log", "same", "5 s"),
]

# Long jobs made of several runs: (env assignments, script and args, archived log).
MULTI = {
    "cert-093-gap-runs": [
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813237317601978,0.6813253984268645,0.6813270650935311 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p0.log"),
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813270650935311,0.6813287317601978,0.6813303984268645 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p1.log"),
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813303984268645,0.6813320650935312,0.6813337317601977 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p2.log"),
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813337317601977,0.6813353984268644,0.6813370650935311 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p3.log"),
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813370650935311,0.6813387317601978,0.6813403984268644 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p4.log"),
        ("GAPSTOP=1 MAXIT=30", "ctK.py 0.6813403984268644,0.6813420650935311,0.6813437317601978 0.003 1.5 0.001 cn3_qA_fine.npy", "odd-p-trunc/logs/cont_truncK_gap_mb_p5.log"),
    ],
    "cert-093-exact-c": [
        ("", "cert_exactc.py 0.9 3 0.12 0.005 0.68 0.681 0.6810579", "odd-p-trunc/logs/cert_hump_exactc_a.log"),
        ("", "cert_exactc.py 0.9 3 0.12 0.005 0.6811 0.6812 0.6813", "odd-p-trunc/logs/cert_hump_exactc_b.log"),
        ("", "cert_exactc.py 0.9 3 0.12 0.005 0.68133 -1", "odd-p-trunc/logs/cert_hump_exactc_c.log"),
    ],
}

# Long jobs: by default only their archived logs are checked. (name, working dir,
# script and args, archived logs, completion regex, approximate time).
LONG = [
    ("annealed-checks", "annealed/calc", "checks.py", ["annealed/logs/checks.log"], r"E_t", "5 min"),
    ("cert-094-far-high", "certify-even/calc", "cert_far.py 0.3 0.6754108874297574 188 0.29 high",
     ["certify-even/logs/cert_far_high.log"], r"^# DONE 188 strips", "5 min"),
    ("cert-094-far-lowb", "certify-even/calc", "cert_far.py 0.25 0.3 50 0.29 lowb",
     ["certify-even/logs/cert_far_lowb.log"], r"^# DONE 50 strips", "3 min"),
    ("cert-094-far-lowa", "certify-even/calc", "cert_far.py 0.2105 0.25 79 0.29 lowa",
     ["certify-even/logs/cert_far_lowa.log"], r"^# DONE 79 strips", "15 min"),
    ("cert-094-far-low", "certify-even/calc", None,
     ["certify-even/logs/cert_far_low.log"], r"^strip 1 e=\[0\.2100000,0\.2105000\]", "20 min (strips 0 and 1)"),
    ("cert-094-low", "certify-even/calc", "cert_low.py 0.20919365 0.2095 16 0.29 low geom",
     ["certify-even/logs/cert_low.log"], r"^# DONE 16 strips", "6 min"),
    ("cert-093-hump", "odd-p-trunc/calc/cont", None,
     ["odd-p-trunc/logs/cont_trunc_hump.log"], r"^strip 8 .*fails_total=0", "5 min"),
    ("cert-093-strips9-10-high", "odd-p-trunc/calc/cont",
     "ct3.py 0.6813137317601978,0.6813187317601978,0.6813237317601978,0.6813287317601978,"
     "0.6813337317601978,0.6813387317601978,0.6813437317601978 0.125 1.5 0.003 cn3_qA_fine.npy",
     ["odd-p-trunc/logs/cont_trunc_hump_s9s10_mb_qhi.log"], r"^# DONE 6 strips, 1915 boxes certified, 0 failed", "5 min"),
    ("cert-093-strip9-low", "odd-p-trunc/calc/cont", None,
     ["odd-p-trunc/logs/cont_trunc_hump_s9_mb_qlo.log"], r"certified", "stopped after two strips"),
    ("cert-093-gap-runs", "odd-p-trunc/calc/cont", None,
     [f"odd-p-trunc/logs/cont_truncK_gap_mb_p{i}.log" for i in range(6)], r"^# DONE .* 0 failed boxes", "6 x 5 min"),
    ("cert-093-exact-c", "odd-p-trunc/calc", None,
     [f"odd-p-trunc/logs/cert_hump_exactc_{x}.log" for x in "abc"], r"^CERT e=.* certified 48/48", "3 x 10 min"),
    ("c0-map-p4", "c-near-1/c0/calc", None,
     ["c-near-1/c0/logs/grid_p4.log"], r"c=", "40 min"),
    ("c0-map-p5", "c-near-1/c0/calc", "scan_c0.py grid 5 0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.99 25 0.002",
     ["c-near-1/logs/c0map_p5_mb.log"], r"c=", "35 min"),
    ("c0-map-p6", "c-near-1/c0/calc", "scan_c0.py grid 6 0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.99 25 0.002",
     ["c-near-1/logs/c0map_p6_mb.log"], r"c=", "35 min"),
    ("explicit-c-near-low2", "explicit-c/calc", "certnear_c.py 9/16 19/32 4 3/16 1/2",
     ["explicit-c/logs/near_low2.log"], r"^# DONE", "2 min"),
    ("explicit-c-near-a", "explicit-c/calc", "certnear_c.py 19/32 25/32 24 5/16 1/2",
     ["explicit-c/logs/near_a.log"], r"^# DONE", "12 min"),
    ("explicit-c-near-b", "explicit-c/calc", "certnear_c.py 25/32 1 28 5/16 1/2",
     ["explicit-c/logs/near_b.log"], r"^# DONE", "30 min"),
    ("explicit-c-far-low", "explicit-c/calc", "certfar_c.py 9/16 19/32 4 11/64 1/2",
     ["explicit-c/logs/far_low.log"], r"^# DONE", "26 min"),
    ("explicit-c-far-a", "explicit-c/calc", "",
     ["explicit-c/logs/far_a.log"], r"^cbox 0 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-box 0 only is used)"),
    ("explicit-c-far-a2", "explicit-c/calc", "",
     ["explicit-c/logs/far_a2.log"], r"^cbox 0 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-box 0 only is used)"),
    ("explicit-c-far-a3", "explicit-c/calc", "",
     ["explicit-c/logs/far_a3.log"], r"^cbox 5 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-boxes 0-5 are used)"),
    ("explicit-c-far-a4", "explicit-c/calc", "",
     ["explicit-c/logs/far_a4.log"], r"^cbox 1 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-boxes 0-1 are used)"),
    ("explicit-c-far-c1", "explicit-c/calc", "",
     ["explicit-c/logs/far_c1.log"], r"^cbox 2 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-boxes 0-2 are used)"),
    ("explicit-c-far-c2", "explicit-c/calc", "",
     ["explicit-c/logs/far_c2.log"], r"^cbox 2 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-boxes 0-2 are used)"),
    ("explicit-c-far-b1", "explicit-c/calc", "",
     ["explicit-c/logs/far_b1.log"], r"^cbox 2 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-boxes 0-2 are used)"),
    ("explicit-c-far-b2", "explicit-c/calc", "",
     ["explicit-c/logs/far_b2.log"], r"^cbox 0 ", "interrupted run, see EXPLICIT-C.md 4.2 (c-box 0 only is used)"),
    ("explicit-c-far-m1", "explicit-c/calc", "certfar_c.py 85/128 87/128 2 9/32 1/2",
     ["explicit-c/logs/far_m1.log"], r"^# DONE", "6 min"),
    ("explicit-c-far-m2", "explicit-c/calc", "certfar_c.py 89/128 3/4 7 9/32 1/2",
     ["explicit-c/logs/far_m2.log"], r"^# DONE", "34 min"),
    ("explicit-c-far-m3", "explicit-c/calc", "certfar_c.py 99/128 13/16 5 9/32 1/2",
     ["explicit-c/logs/far_m3.log"], r"^# DONE", "26 min"),
    ("explicit-c-far-m4", "explicit-c/calc", "certfar_c.py 107/128 7/8 5 9/32 1/2",
     ["explicit-c/logs/far_m4.log"], r"^# DONE", "27 min"),
    ("explicit-c-far-m5", "explicit-c/calc", "certfar_c.py 115/128 15/16 5 9/32 1/2",
     ["explicit-c/logs/far_m5.log"], r"^# DONE", "33 min"),
    ("explicit-c-far-m6a", "explicit-c/calc", "certfar_c.py 121/128 31/32 3 9/32 1/2",
     ["explicit-c/logs/far_m6a.log"], r"^# DONE", "40 min"),
    ("explicit-c-far-m6b", "explicit-c/calc", "certfar_c.py 31/32 1 4 9/32 1/2",
     ["explicit-c/logs/far_m6b.log"], r"^# DONE", "53 min"),
]

FAIL_PATTERNS = [r"\bFAIL\b(?! 0)", r"fails_total=[1-9]", r"\b[1-9][0-9]* failed boxes", r"Traceback"]
TIMING = [re.compile(r"\(\s*[0-9.]+\s*s[^)]*\)"), re.compile(r"\b[0-9]+(\.[0-9]+)?\s*s\b"),
          re.compile(r"time [0-9.]+s"), re.compile(r"[0-9.]+s (user|system)"), re.compile(r"[0-9:.]+ total")]


def normalize(text):
    out = []
    skip_next = False
    for line in text.splitlines():
        if skip_next and line[:1] in " \t":
            skip_next = False
            continue
        skip_next = False
        if re.search(r"\b\w*Warning: ", line):
            skip_next = True
            continue
        if re.match(r"^\s+it [0-9]+: ", line):
            continue
        if re.match(r"^#\s*total\b", line) or "cpu" in line and "total" in line:
            continue
        for pat in TIMING:
            line = pat.sub("", line)
        out.append(line.rstrip())
    return [x for x in out if x]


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
    required = {MAIN + ".tex", MAIN + ".pdf", "reproduce.py", "reproduce.sh", "requirements.txt",
                "certify-even/calc/iv.py", "certify-even/logs/cert_low.log"}
    missing = {x for x in required if x not in seen and "evidence/" + x not in seen}
    assert not missing, missing
    print(f"Verified {len(seen)} file hashes.", flush=True)


MP_SCRIPTS = ("cubic_coef.py", "cubic_closed.py", "cubic_dKdc.py", "v4_check.py")


def run_job(work, name, wdir, cmd, log_dir, extra_env=""):
    env = dict(os.environ, **dict(kv.split("=", 1) for kv in extra_env.split()), PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MPLCONFIGDIR=str(work / "mpl"))
    out = log_dir / (name + ".txt")
    print(f"[{name}] {cmd}", flush=True)
    with out.open("w") as fh:
        py = os.environ.get("PYTHON_MP", sys.executable) if any(m in cmd for m in MP_SCRIPTS) else sys.executable
        r = subprocess.run([py, "-B", *cmd.split()], cwd=work / "evidence" / wdir, env=env,
                           stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"{name} exited with {r.returncode}; see {out}")
    return out.read_text(errors="replace")


def compare(name, new, archived, mode):
    if mode in ("same", "tiny"):
        a, b = normalize(new), normalize(archived)
        if mode == "tiny":
            sci = re.compile(r"[-+]?[0-9.]+e[-+][0-9]+")
            tiny = lambda t: sci.sub(lambda m: "<tiny>" if abs(float(m.group())) < 1e-12 else m.group(), t)
            a, b = [tiny(x) for x in a], [tiny(x) for x in b]
        if a != b:
            diff = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y][:3]
            raise AssertionError(f"{name}: output differs from archive ({len(a)} vs {len(b)} lines), first: {diff}")
    else:
        rx = mode.split(":", 1)[1]
        assert re.search(rx, new, re.M), f"{name}: missing {rx}"
    for pat in FAIL_PATTERNS:
        assert not re.search(pat, new), f"{name}: failure marker {pat}"
    print(f"[{name}] matches the archived log.", flush=True)


def check_archive(name, logs, done):
    for rel in logs:
        text = (ROOT / "evidence" / rel).read_text(errors="replace")
        assert re.search(done, text, re.M), f"{name}: {rel} lacks completion marker {done}"
        for pat in FAIL_PATTERNS:
            assert not re.search(pat, text), f"{name}: {rel} contains {pat}"
    print(f"[{name}] archived logs complete, no failure marker ({len(logs)} file(s)).", flush=True)


def build_pdf():
    env = dict(os.environ, SOURCE_DATE_EPOCH="1796774400", TZ="UTC", FORCE_SOURCE_DATE="1")
    BUILD.mkdir(exist_ok=True)
    if shutil.which("tectonic"):
        cache = Path(env.get("TECTONIC_CACHE_DIR", BUILD / "tex-cache"))
        cache.mkdir(exist_ok=True)
        env["TECTONIC_CACHE_DIR"] = str(cache.absolute())
        args = ["tectonic", "--untrusted", "--keep-logs", "-o", str(BUILD), MAIN + ".tex"]
        if subprocess.run(args[:1] + ["--only-cached"] + args[1:], cwd=ROOT, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT).returncode:
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    elif shutil.which("pdflatex"):
        args = ["pdflatex", "-halt-on-error", "-no-shell-escape", "-interaction=batchmode",
                f"-output-directory={BUILD}", MAIN + ".tex"]
        for _ in range(3):
            subprocess.run(args, cwd=ROOT, env=env, check=True)
    else:
        raise RuntimeError("Building the PDF requires Tectonic or pdflatex.")
    log = (BUILD / (MAIN + ".log")).read_text(errors="replace")
    assert all(x not in log for x in ("undefined references", "undefined citations"))
    print(f"Built build/{MAIN}.pdf.", flush=True)


def main():
    if not __debug__:
        sys.exit("Enable Python assertions.")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checks-only", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--run", nargs="+", metavar="NAME")
    a = ap.parse_args()
    if a.list:
        for n, d, c, log, mode, t in SHORT:
            print(f"short  {n:28s} {t:>12s}  evidence/{d}: {c}")
        for n, d, c, logs, done, t in LONG:
            how = c or (f"{len(MULTI[n])} runs, see --run" if n in MULTI else "(archived log only, see the notes)")
            print(f"long   {n:28s} {t:>12s}  evidence/{d}: {how}")
        return
    verify_hashes()
    BUILD.mkdir(exist_ok=True)
    log_dir = BUILD / "certificates"
    log_dir.mkdir(exist_ok=True)
    short = {j[0]: j for j in SHORT}
    long_ = {j[0]: j for j in LONG}
    with TemporaryDirectory(prefix="replay-", dir=BUILD) as tmp:
        work = Path(tmp)
        shutil.copytree(ROOT / "evidence", work / "evidence")
        if a.run:
            for name in a.run:
                if name in short:
                    n, d, c, log, mode, _ = short[name]
                    compare(n, run_job(work, n, d, c, log_dir), (ROOT / "evidence" / log).read_text(), mode)
                elif name in MULTI:
                    n, d = long_[name][:2]
                    for i, (ev, c, log) in enumerate(MULTI[name]):
                        new = run_job(work, f"{n}-{i}", d, c, log_dir, ev)
                        compare(f"{n}-{i}", new, (ROOT / "evidence" / log).read_text(), "same")
                elif name in long_ and long_[name][2]:
                    n, d, c, logs, done, _ = long_[name]
                    new = run_job(work, n, d, c, log_dir)
                    if len(logs) == 1:
                        compare(n, new, (ROOT / "evidence" / logs[0]).read_text(), "same")
                else:
                    sys.exit(f"{name}: unknown job, or an archived run whose exact commands are not "
                             "recorded; only its archived log is checked (see --list and the notes).")
            return
        for n, d, c, log, mode, _ in SHORT:
            compare(n, run_job(work, n, d, c, log_dir), (ROOT / "evidence" / log).read_text(), mode)
    for n, d, c, logs, done, _ in LONG:
        check_archive(n, logs, done)
    print("All selected checks passed.", flush=True)
    if not a.checks_only:
        build_pdf()


if __name__ == "__main__":
    main()
