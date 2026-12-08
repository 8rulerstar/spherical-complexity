"""Check the archived source, run the numerical suites and rebuild the article offline."""
import argparse
import csv
from decimal import Decimal
import hashlib
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
BUILD = ROOT/"build"
MAIN = "spherical-complexity"

def archived_files():
    return sorted(p for p in ROOT.rglob("*") if p.is_file()
                  and p.relative_to(ROOT).parts[0] != "build"
                  and "__pycache__" not in p.parts
                  and p.name not in {"SHA256SUMS", ".DS_Store"})

def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def manifest_text():
    return "".join(f"{hash_file(p)}  {p.relative_to(ROOT).as_posix()}\n" for p in archived_files())

def verify_manifest():
    expected = (ROOT/"SHA256SUMS").read_text()
    if expected != manifest_text():
        raise ValueError("Archive manifest mismatch, missing file, or unlisted file.")
    for name in (f"{MAIN}.tex", f"{MAIN}.pdf", "checks/run.py", "checks/R/bounds.csv", "certificates/verified.txt"):
        if not (ROOT/name).is_file():
            raise FileNotFoundError(name)
    print(f"Verified {len(expected.splitlines())} archived files.",flush=True)

def check_article_table():
    source = "\n".join(p.read_text() for p in [ROOT/f"{MAIN}.tex", *sorted((ROOT/"sections").glob("*.tex"))])
    for path in re.findall(r"\\file\{(checks/[^}]+)\}",source):
        if not (ROOT/path).exists():
            raise FileNotFoundError(path)
    with (ROOT/"checks/R/bounds.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==3
    for row in rows:
        values = [row["lower_from_Q"],row["upper_R"],row["continuous_KDK_numeric_from_O"]]
        matches = [line for line in source.splitlines() if row["energy"] in line and all(v in line for v in values)]
        if len(matches) != 1:
            raise ValueError(f"Expected one manuscript row with outward bounds at E={row['energy']}: {values}")
        assert Decimal(values[1])-Decimal(values[0])==Decimal(row["width"])
    print("Verified all six displayed endpoints and the three numerical continuous references.",flush=True)

def cached_bundle():
    paths = [os.environ.get("TECTONIC_CACHE_DIR"), ROOT/"build/tex-cache",
             Path.home()/".cache/Tectonic", Path.home()/"Library/Caches/Tectonic",
             Path.home()/".cache/tectonic", Path.home()/"Library/Caches/tectonic",
             Path.home()/"Library/Caches/TectonicProject.Tectonic"]
    for path in paths:
        if path and (Path(path)/"bundles").is_dir():
            return Path(path).resolve()
    if os.environ.get("S_TECTONIC_DOWNLOAD")=="1":
        return None
    raise RuntimeError("Set TECTONIC_CACHE_DIR to a populated Tectonic bundle cache, supply TECTONIC_BUNDLE, "
                       "or set S_TECTONIC_DOWNLOAD=1 to let Tectonic fetch its default bundle into build/tex-cache.")

def compile_tex(engine):
    with TemporaryDirectory(dir=BUILD) as td:
        stage = Path(td)
        for f in ROOT.glob("*.tex"):
            shutil.copyfile(f,stage/f.name)
        for sub in ("sections","figures"):
            shutil.copytree(ROOT/sub,stage/sub)
        env=dict(os.environ,SOURCE_DATE_EPOCH="1796688000", FORCE_SOURCE_DATE="1",TZ="UTC",
                 TMPDIR=str(stage), TEXMFVAR=str(stage/"texmf-var"),TEXMFCONFIG=str(stage/"texmf-config"),
                 XDG_CACHE_HOME=str(stage/"xdg"), XDG_CONFIG_HOME=str(stage/"config"))
        if engine == "tectonic":
            bundle = os.environ.get("TECTONIC_BUNDLE")
            cache = stage/"cache"
            if bundle:
                os.makedirs(cache)
                extra=["--bundle",str(Path(bundle).resolve())]
            elif (source:=cached_bundle()) is not None:
                shutil.copytree(source,cache)
                extra=[]
            else:
                # First build fills build/tex-cache from the network; the second build reuses it offline.
                cache=BUILD/"tex-cache"
                extra=[]
            env["TECTONIC_CACHE_DIR"]=str(cache)
            offline=["--only-cached"] if (cache/"bundles").is_dir() or bundle else []
            command=["tectonic",*offline,"--untrusted","--keep-logs",*extra,f"{MAIN}.tex"]
            repetitions=1
        else:
            command=["pdflatex","-no-shell-escape","-recorder","-halt-on-error","-interaction=batchmode",f"{MAIN}.tex"]
            repetitions=3
        for _ in range(repetitions):
            output=subprocess.run(command,cwd=stage,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if output.returncode:
                texlog=stage/f"{MAIN}.log"
                raise RuntimeError(output.stdout.decode(errors="replace")[-2500:] +
                                   (texlog.read_text(errors="replace")[-4000:] if texlog.exists() else ""))
        log=(stage/f"{MAIN}.log").read_text(errors="replace")
        errors=[line for line in log.splitlines() if any(x in line for x in
                ("Overfull \\hbox","Overfull \\vbox","Missing character:","undefined references",
                 "undefined citations","multiply defined","multiply-defined","LaTeX Error"))]
        if errors:
            raise ValueError("\n".join(errors))
        pdf=(stage/f"{MAIN}.pdf").read_bytes()
        assert pdf.startswith(b"%PDF")
        return pdf

def build_twice(check_archived):
    desired=os.environ.get("S_TEX_ENGINE")
    candidates=(desired,) if desired else ("tectonic","pdflatex")
    engine=next((x for x in candidates if x in ("tectonic","pdflatex") and shutil.which(x)),None)
    if not engine:
        raise RuntimeError("The PDF build requires Tectonic with a local bundle or TeX Live with pdflatex.")
    first=compile_tex(engine)
    again=compile_tex(engine)
    if first!=again:
        raise ValueError("Two isolated PDF builds produced different bytes.")
    archived=ROOT/f"{MAIN}.pdf"
    digest=hashlib.sha256(first).hexdigest()
    (BUILD/f"{MAIN}.pdf").write_bytes(first)
    same=archived.exists() and archived.read_bytes()==first
    if check_archived and engine=="tectonic" and not same:
        raise ValueError("The reconstructed Tectonic PDF differs from the archived PDF. Check engine and bundle versions.")
    print(f"Two isolated {engine} builds matched. SHA-256 {digest}.",flush=True)
    if check_archived:
        print(f"Bytes match the archived PDF: {same}",flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--checks-only",action="store_true")
    group.add_argument("--pdf-only",action="store_true")
    args=parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Python assertions must be enabled.")
    BUILD.mkdir(exist_ok=True)
    verify_manifest()
    if not args.pdf_only:
        subprocess.run([sys.executable,"-B",str(ROOT/"checks/run.py")],check=True)
        check_article_table()
    if not args.checks_only:
        build_twice(check_archived=True)

if __name__=="__main__":
    main()
