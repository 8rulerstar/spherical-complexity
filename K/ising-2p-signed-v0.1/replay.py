"""Run from the unpacked directory with Python 3, NumPy and SciPy."""
import argparse,sys,subprocess,pathlib,concurrent.futures,hashlib,os
if not __debug__:raise SystemExit('Assertions required')
base=pathlib.Path(__file__).resolve().parent
os.chdir(base)
cli=argparse.ArgumentParser()
cli.add_argument('--workers',type=int,choices=range(1,5),default=1)
cli.add_argument('--save',type=pathlib.Path)
cli.add_argument('--verify-only',action='store_true')
args=cli.parse_args()
for line in pathlib.Path('SHA256SUMS').read_text().splitlines():
 h,n=line.split('  ',1)
 if hashlib.sha256(pathlib.Path(n).read_bytes()).hexdigest()!=h:raise SystemExit('hash mismatch '+n)
if args.verify_only:print('Hashes OK');sys.exit()
if args.save:args.save.mkdir(parents=True,exist_ok=False)
def job(s):
 r=subprocess.run([sys.executable,'-B','-u',*s.split()],text=True,capture_output=True)
 if args.save:(args.save/(s.replace(' ','_')+'.txt')).write_text(r.stdout+r.stderr)
 lines=r.stdout.splitlines()
 ok=bool(r.returncode==0 and lines and (lines[-1].startswith('PASS') or lines[-1]=='True'))
 print('OK' if ok else 'FAIL',s,flush=True)
 if not ok:print((r.stdout+r.stderr)[-900:])
 return ok
jobs=pathlib.Path('jobs.txt').read_text().splitlines()
assert len(set(jobs))==len(jobs)==43
with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:ans=list(ex.map(job,jobs))
assert all(ans)
print(len(ans),'jobs passed')
