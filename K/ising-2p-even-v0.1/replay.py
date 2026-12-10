"""Replay this addendum with Python 3, NumPy and SciPy. Allow several minutes."""
import argparse, hashlib, sys, subprocess, os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
if not __debug__: raise SystemExit('Re-enable Python assertions')
base=Path(__file__).resolve().parent
cli=argparse.ArgumentParser()
cli.add_argument('--workers',type=int,choices=range(1,5),default=1)
cli.add_argument('--verify-only',action='store_true')
cli.add_argument('--save',type=Path,help='Optional new directory for fresh logs')
args=cli.parse_args()
for line in (base/'SHA256SUMS').read_text().splitlines():
    h,name=line.split('  ',1)
    if hashlib.sha256((base/name).read_bytes()).hexdigest()!=h: raise SystemExit('Hash mismatch '+name)
print('Hashes verified',flush=True)
if args.verify_only: sys.exit(0)
if args.save:args.save.mkdir(parents=True,exist_ok=False)
jobs=['split4.py far','cover.py crit 8 254','band.py 2.5 2.625 .46875 16','layers.py 3.125 4.625 .3125 2',
'compact-run.py crit','cover.py crit 256 256','cover.py low 8 254','cover.py axis 8 254','cover.py low 256 256','cover.py axis 256 256',
'layers.py 2.625 2.75 .40625 8','layers.py 2.75 3.125 .375 4','split4.py near','compact-run.py axis','unear.py low','edges.py','exact.py','limits.py','grid.py']
tasks=[('even',s) for s in jobs+['critical.py','p4_witness.py']]
tasks+=[('uniform','tailbox.py 4.625 8 256 16 .25')]
for folder,other in [('four',['tight4.py far','ends4.py']),('six',['actual6.py crit 6 6','cover.py axis 6 6','cover.py low 6 6','six-end.py'])]:
    tasks.extend((folder,s) for s in other+['compact-run.py crit','compact-run.py axis','unear.py low','exact.py'])
def run(item):
    folder,s=item
    tag=folder+'_'+s.replace(' ','_')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1')
    p=subprocess.run([sys.executable,'-B','-u',*s.split()],cwd=base/'cert'/folder,text=True,capture_output=True,env=env)
    if p.returncode: raise RuntimeError(tag+' '+p.stderr[-800:])
    lines=p.stdout.strip().splitlines()
    if s=='grid.py':
        grid=[v.split() for v in lines]
        assert [int(v[0]) for v in grid]==list(range(8,256,2))
        assert sum(int(v[1]) for v in grid)==2594452 and all(int(v[2])==0 for v in grid)
    elif s.startswith(('layers','band')):assert lines[-1]=='True'
    elif s=='p4_witness.py':assert lines[-1]=='P4 PAIR VIOLATION CERTIFIED'
    elif folder=='uniform':assert 'fail 0 ' in p.stdout
    else:assert lines[-1].startswith('PASS')
    if args.save:(args.save/(tag+'.txt')).write_text(p.stdout)
    print('PASS',tag,flush=True)
with ThreadPoolExecutor(max_workers=args.workers) as pool:list(pool.map(run,tasks))
print('All',len(tasks),'jobs passed')
