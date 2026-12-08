from pathlib import Path
from decimal import Decimal as D
import sys
P=Path(__file__).parent;src=P.parent/'shape-proof'
def select(en):
    candidates=[]
    for f in (src/'selected.txt').read_text().splitlines()+[k.name for k in P.glob('part-*.log')]:
        path=P/f'primary-{en}-{f}'
        if path.exists():
            t=path.read_text().split();candidates.append((D(t[0]),D(t[1]),int(t[2]),f))
    state={D('.99'):(0,[])}
    for l,h,n,f in sorted(candidates,reverse=True):
        if h in state and (l not in state or state[l][0]>n+state[h][0]):
            state[l]=(n+state[h][0],[f]+state[h][1])
    if D('.01') not in state:
        end=D('.01');holes=[]
        for l,h,n,f in sorted(candidates):
            if l>end:holes.append((end,l))
            end=max(end,h)
        print('uncovered',holes);return False
    n,fs=state[D('.01')];(P/f'selected-{en}.txt').write_text('\n'.join(fs)+'\n')
    print('selected',len(fs),n);return True
if __name__=='__main__':select(sys.argv[1])
