from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import subprocess,sys
P=Path(__file__).parent
def one(q):
    q=str(float(q));log=P/f'pilot-{q}.log'
    with log.open('w') as out:
        if not (P/f'planes-{q}.txt').exists():
            r=subprocess.run([sys.executable,'-B',str(P/'planes.py'),q],stdout=out,stderr=out)
            if r.returncode:return q,r.returncode
        with (P/f'integrals-{q}.txt').open('w') as iv:
            r=subprocess.run([sys.executable,'-B',str(P/'plane_integrals.py'),q],stdout=iv,stderr=out)
    return q,r.returncode
if __name__=='__main__':
    qs=sys.argv[1:]
    with ProcessPoolExecutor(5) as pool:
        for p in pool.map(one,qs):print(p,flush=True)
