"""Append microscopic macro-grid entropy planes at low overlap."""
import os,sys,subprocess,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def go(k):
    key=str(float(k))
    ops=['planes.py','plane_integrals.py','single.py']
    with tempfile.TemporaryDirectory(dir=root) as tmp0:
        tmp=Path(tmp0)
        for name in ops:(tmp/name).write_bytes((root/name).read_bytes())
        with (tmp/'run.log').open('w') as f:subprocess.run([sys.executable,'-B',tmp/'planes.py',key],cwd=tmp,stdout=f,env=env,check=True)
        pts=(tmp/f'planes-{key}.txt').read_text()
        with (tmp/'data').open('w') as f:subprocess.run([sys.executable,'-B',tmp/'plane_integrals.py',key],cwd=tmp,stdout=f,env=env,check=True)
        pp=root/f'planes-{key}.txt';ip=root/f'integrals-{key}.txt'
        old=pp.read_text().splitlines() if pp.exists() else []
        if (root/f'micro-{key}.log').exists():return
        newints=(tmp/'data').read_text().splitlines()
        add=[];ints=[]
        for row,y in zip(pts.splitlines(),newints):
            if row not in old:
                add.append(row);ints.append(str(len(old)+len(add)-1)+' '+' '.join(y.split()[1:]))
        if add:
            orig=ip.read_text() if ip.exists() else ''
            pp.write_text('\n'.join(old+add)+'\n');ip.write_text(orig+'\n'.join(ints)+'\n')
        (root/f'micro-{key}.log').write_text((tmp/'run.log').read_text())
        return key,len(add)
if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:
        for ans in pool.map(go,sys.argv[1:]):print(ans,flush=True)
