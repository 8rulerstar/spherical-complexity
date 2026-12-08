from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
from decimal import Decimal as D
import upper
P=Path(__file__).parent;src=P.parent/'shape-proof'
def task(args):
    name,en,mode=args;t=((P if name.startswith('part-') else src)/name).read_text().split();lo,hi=t[1:3]
    out=P/f'{mode}-{en}-{name}'
    if out.exists():return name,'exists'
    keys=t[6:]
    extra=P/f'extra-{en}-{lo}-{hi}.txt'
    if extra.exists():keys+=extra.read_text().split()
    if mode=='primary':
        z=upper.check(lo,hi,keys,upper.A('-1e-10'),1100000,upper.A(str(2*(D(en)-D('.758')))))
        if z[0]:out.write_text(f'{lo} {hi} {z[2]}\n')
        else:return name,('fail',upper.witness)
    else:
        from cleared import certify,bank,R
        n=certify(D(lo),D(hi),bank(keys),R(str(2*(D(en)-D('.758')))))
        out.write_text(f'{lo} {hi} {n}\n')
    return name,'pass'
if __name__=='__main__':
    en=sys.argv[1];mode=sys.argv[2];names=(src/'selected.txt').read_text().splitlines()
    if (P/f'selected-{en}.txt').exists():names=(P/f'selected-{en}.txt').read_text().splitlines()
    elif mode=='independent':names+=[f.name for f in P.glob('part-*.log')]
    if mode=='independent':names=[n for n in names if (P/f'primary-{en}-{n}').exists()]
    if len(sys.argv)>3:names=[n for n in names if sys.argv[3] in n]
    with ProcessPoolExecutor(5) as pool:
        for k,res in pool.map(task,[(name,en,mode) for name in names]):print(k,res,flush=True)
