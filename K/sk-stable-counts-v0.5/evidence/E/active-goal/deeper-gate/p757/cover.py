"""Build shrinking overlap slabs and certify the union in all macro coordinates."""
from decimal import Decimal
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
import os,sys
from global_box import check,A
from sweep import run as build
root=Path(__file__).parent
def keys():
    avail=[]
    for file in root.glob('integrals-*.txt'):
        k=file.name.removeprefix('integrals-').removesuffix('.txt')
        p=root/f'planes-{k}.txt'
        if p.exists() and p.stat().st_size and len(file.read_text().splitlines())==len(p.read_text().splitlines()):
            avail.append(k)
    return avail
def rec(l,r,dep):
    m=(l+r)/2
    path=root/f'slab-{l}-{r}.log'
    if path.exists() and path.read_text().startswith('PASS'):return
    avail=keys()
    ks=sorted(avail,key=lambda s:abs(float(s)-float(m)))[:6]
    try:
        ans=check(str(l),str(r),ks,A('-1e-9'),350000)
    except AssertionError:
        ans=(False,0,0,0)
    if ans[0]:
        path.write_text(f'PASS {l} {r} {ans[1]} {ans[2]} {ans[3]} {" ".join(ks)}\n')
        print(l,r,'pass',ans[2],flush=True)
    else:
        print(l,r,'refine',dep,flush=True)
        assert dep<11,(l,r)
        if str(float(m)) not in avail:build(str(m))
        rec(l,m,dep+1)
        rec(m,r,dep+1)
if __name__=='__main__':
    keys0=[Decimal(x) for x in sys.argv[1:]]
    with ThreadPoolExecutor(max_workers=3) as pool:
        fs=[pool.submit(rec,l,r,0) for l,r in zip(keys0,keys0[1:])]
        for f in fs:f.result()
