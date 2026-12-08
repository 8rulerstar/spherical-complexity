from pathlib import Path
import sys
from decimal import Decimal as D
p=Path(__file__).parent;src=p.parent/'shape-proof'
def report(en):
    picked=p/f'selected-{en}.txt'
    z=(picked if picked.exists() else src/'selected.txt').read_text().splitlines()
    for mode in ['primary','independent']:
        n=0;miss=[];last=D('.01');anchors=set();count=0
        for f in z:
            row=((p if f.startswith('part-') else src)/f).read_text().split();lo,hi=row[1:3]
            anchors.update(k for k in row[6:] if (p/f'planes-{k}.txt').exists())
            assert D(lo)==last and D(hi)>last;last=D(hi)
            g=p/f'{mode}-{en}-{f}'
            ex=p/f'extra-{en}-{lo}-{hi}.txt'
            if ex.exists():anchors.update(ex.read_text().split())
            if not g.exists():miss.append(f);continue
            ss=g.read_text().split();assert tuple(map(D,ss[:2]))==(D(lo),D(hi)) and int(ss[2])>0
            n+=int(ss[2])
        assert last==D('.99')
        count=sum(2*len((p/f'integrals-{k}.txt').read_text().splitlines()) for k in anchors)
        print(mode,en,len(z)-len(miss),'of',len(z),'slabs',n,'nodes',len(anchors),'added banks',count,'added signed normalizers','pending',miss,flush=True)
    return miss
if __name__=='__main__':report(sys.argv[1])
