from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from decimal import Decimal as D
from hashlib import sha256
import sys
P=Path(__file__).parent
def check(t):
    row,mode=t;lo,hi,*keys=row.split()
    if mode=='primary':
        import upper
        res=upper.check(lo,hi,keys,upper.A('-1e-10'),1800000,upper.A('.0001'))
        assert res[0],row
        n=res[2]
    else:
        from cleared import certify,bank,R
        n=certify(D(lo),D(hi),bank(keys),R('.0001'))
    return lo,hi,n
if __name__=='__main__':
    mode=sys.argv[1];assert mode in ('primary','independent')
    for row in (P/'pinned-inputs.sha256').read_text().splitlines():
        h,k=row.split('  ');assert sha256((P/k).read_bytes()).hexdigest()==h,k
    rows=(P/'pinned-banks.txt').read_text().splitlines()
    cs=[]
    with ProcessPoolExecutor(4) as pool:
        for lo,hi,n in pool.map(check,[(row,mode) for row in rows]):
            cs.append(f'{lo} {hi} {n}')
    (P/f'pinned-{mode}-nodes.txt').write_text('\n'.join(cs)+'\n')
    print(mode,len(cs),'slabs',sum(int(t.split()[2]) for t in cs),'nodes')
