from pathlib import Path
from hashlib import sha256
from decimal import Decimal as D
P=Path(__file__).parent;src=P.parent/'shape-proof';en='.75805'
def cov():
    rows=[];checks={};prev=D('.01');newkeys=set()
    for name in (P/f'selected-{en}.txt').read_text().splitlines():
        r=((P if name.startswith('part-') else src)/name).read_text().split();lo,hi=r[1:3];assert D(lo)==prev;prev=D(hi)
        ex=P/f'extra-{en}-{lo}-{hi}.txt'
        supplement=ex.read_text().split() if ex.exists() else []
        if D(lo)==D('.9225') and D(hi)==D('.925'):supplement=['dense923']
        keys=list(dict.fromkeys(r[6:]+supplement))
        for k in keys:
            here=P if (P/f'planes-{k}.txt').exists() else src
            if here==P:newkeys.add(k)
            for tp in ['planes','integrals']:
                f=here/f'{tp}-{k}.txt';checks[('' if here==P else '../shape-proof/')+f.name]=sha256(f.read_bytes()).hexdigest()
        rows.append(' '.join([lo,hi,*keys]))
    assert prev==D('.99')
    print(len(rows),'slabs',len(newkeys),'supplementary banks',sum(2*len((P/f'integrals-{k}.txt').read_text().splitlines()) for k in newkeys),'signed normalizers')
    (P/'pinned-banks.txt').write_text('\n'.join(rows)+'\n')
    (P/'pinned-inputs.sha256').write_text(''.join(f'{checks[k]}  {k}\n' for k in sorted(checks)))
if __name__=='__main__':cov()
