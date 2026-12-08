from pathlib import Path
import sys
import numpy as np
P=Path(__file__).parent;src=P.parent/'shape-proof'
sys.path.insert(0,str(src))
from check_integrals import prepare,evaluate
def main(en):
    out=set()
    for name in (P/f'selected-{en}.txt').read_text().splitlines():
        t=((P if name.startswith('part-') else src)/name).read_text().split();lo,hi=t[1:3]
        z=P/f'extra-{en}-{lo}-{hi}.txt'
        allkeys=t[6:]+(z.read_text().split() if z.exists() else [])
        out.update(k for k in allkeys if (P/f'planes-{k}.txt').exists())
    pinned=P/'pinned-banks.txt'
    if pinned.exists():
        out=set(k for row in pinned.read_text().splitlines() for k in row.split()[2:] if (P/f'planes-{k}.txt').exists())
    env=[prepare(n) for n in (36,75,150)];N=0;mx=0.
    for k in out:
        a=np.loadtxt(P/f'planes-{k}.txt',ndmin=2);b=np.loadtxt(P/f'integrals-{k}.txt',ndmin=2)
        assert len(a)==len(b)
        for ph,iv in zip(a,b):
            for t in env:
                vals=evaluate(ph[2:-2],t)
                err=np.maximum(iv[[1,3]]-vals,vals-iv[[2,4]]).max()
                if err<2e-8:break
            assert err<4e-7
            N+=2
            mx=max(mx,err)
    print(len(out),'banks',N,'signed values','max exterior error',mx)
if __name__=='__main__':main(sys.argv[1])
