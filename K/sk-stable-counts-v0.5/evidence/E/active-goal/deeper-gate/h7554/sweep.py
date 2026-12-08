"""Produce directed entropy-plane banks at selected overlap anchors."""
import os,sys,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
def run(key):
    key=str(float(key))
    anchors=base/f'planes-{key}.txt'
    cert=base/f'integrals-{key}.txt'
    if not anchors.exists():
        with (base/f'proposal-{key}.log').open('w') as out:
            subprocess.run([sys.executable,'-B','planes.py',key],cwd=base,stdout=out,env=env,check=True)
    if not cert.exists() or len(cert.read_text().splitlines())!=len(anchors.read_text().splitlines()):
        with cert.open('w') as out:
            subprocess.run([sys.executable,'-B','plane_integrals.py',key],cwd=base,stdout=out,env=env,check=True)
    return key,len(anchors.read_text().splitlines())
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=4) as pool:
        for k,n in pool.map(run,sys.argv[1:]):print(k,n,flush=True)
