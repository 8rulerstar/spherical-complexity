"""Transport the validated sextic plane bank a short distance upward in mean."""
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D
from pathlib import Path
import sys

here=Path(__file__).parent
banks=here.parent/'deeper-gate'/'polynomial'
sys.path.insert(0,str(banks))


def slab(arg):
    name,upper=arg
    import translated as tr
    tr.m=2*tr.A(upper)
    tr.b=tr.A('.005')+tr.m-tr.A('1.5156')
    fields=(banks/name).read_text().split()
    l,r=fields[1:3]
    passed,leaves,nodes,depth=tr.check(l,r,fields[6:],tr.A('-1e-10'),3000000,lower='1.5156')
    return l,r,passed,leaves,nodes


if __name__=='__main__':
    names=(banks/'selected.txt').read_text().splitlines()
    end=sys.argv[1] if len(sys.argv)>1 else '.75781'
    assert len(names)==120 and D('.7578')<D(end)<D('.7579')
    args=[(name,end) for name in names]
    with ProcessPoolExecutor(max_workers=4) as pool:
        result=list(pool.map(slab,args))
    result.sort(key=lambda v:D(v[0]))
    assert result[0][0]=='0.01' and D(result[-1][1])==D('.994')
    assert all(D(a[1])==D(b[0]) for a,b in zip(result,result[1:]))
    for left,right,passed,leaves,nodes in result:
        print(left,right,passed,leaves,nodes)
    print('full signed slabs',sum(r[2] for r in result),'of',len(names),'up to',end,flush=True)
    assert all(r[2] for r in result)
