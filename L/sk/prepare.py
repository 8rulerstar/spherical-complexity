"""Read decimal trial data; retain independent exact geometry and a certified log table."""
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path
import json
from math import nextafter,inf
HERE=Path(__file__).resolve().parent
SOURCE=HERE/'inputs'
HISTORICAL=HERE.parents[1]/'K/sk-stable-counts-v0.5/evidence/E/active-goal/e758-frame/shape-proof'
getcontext().prec=85

def cover(rows):
    end=Fraction('0.01')
    for l,r,*_ in rows:
        if Fraction(l)!=end or Fraction(r)<=end: return False
        end=Fraction(r)
    return end==Fraction('.99')

def build(verified=False):
    laws=json.loads((SOURCE/'law.json').read_text())
    selected=[];bank_ids={}
    for name in (SOURCE/'selected.txt').read_text().splitlines():
        _,l,r,_,_,_,*names=(SOURCE/name).read_text().split()
        selected.append([l,r,*names])
        for key in names: bank_ids.setdefault(key,len(bank_ids))
    assert len(selected)==109 and cover(selected)
    assert not cover(selected[:73]+selected[74:])
    clipped=(SOURCE/'clipped.txt').read_text().splitlines()
    table={}
    if verified:
        import csv
        with (HERE/'normalizers.tsv').open() as f:
            for rec in csv.DictReader(f, delimiter='\t'):
                key=tuple(int(rec[k]) for k in ('bank','row','sign'))
                upper=float(rec['hi'])
                assert key not in table
                table[key]=repr(upper)
        assert len(table)==2692
        certified=json.loads((HERE/'one-law.json').read_text())
        old={Fraction(k):Fraction(h) for k,h in (s.split() for s in clipped)}
        assert len(old)==len(certified['hinges'])==22
        clipped=[]
        for k,l,h in certified['hinges']:
            assert Fraction(h)<=old[Fraction(k)]
            clipped.append(f'{k} {h!r}')
    eta=(SOURCE/'gaussian-trials.txt').read_text().splitlines()
    out=[str(len(clipped)),*clipped,str(len(eta)),*[' '.join(s.split()[:2]) for s in eta],str(len(bank_ids))]
    for key in bank_ids:
        pp=(SOURCE/f'planes-{key}.txt').read_text().splitlines()
        ii=(SOURCE/f'integrals-{key}.txt').read_text().splitlines() if not verified else [None]*len(pp)
        assert len(pp)==len(ii)>0
        out.append(str(len(pp)))
        for i,(p,v) in enumerate(zip(pp,ii)):
            ps=p.split()
            assert len(ps)==14
            if verified:
                h1=table[bank_ids[key],i,1];h2=table[bank_ids[key],i,-1]
            else:
                idx,l1,h1,l2,h2=v.split()
                assert int(idx)==i and D(l1)<=D(h1) and D(l2)<=D(h2)
            out.append(' '.join([ps[-4],ps[-3],h1,h2]))
    out.append(str(len(selected)))
    for l,r,*keys in selected:
        out.append(' '.join([l,r,str(len(keys)),*map(str,(bank_ids[k] for k in keys))]))
    assert laws['vlo']=='.550049999997' and laws['vhi']=='.550050000003'
    (HERE/'trials.txt').write_text('\n'.join(out)+'\n')
    with (HERE/'log-table.txt').open('w') as f:
        for i in range(129):
            # Decimal.ln is correctly rounded; add an absolute 10^-83 margin.
            y = (D(1)+D(i)/128).ln()
            # Around zero use a moderate, explicit enclosure as well.
            lr=Fraction(y)-Fraction(1,10**83);hr=Fraction(y)+Fraction(1,10**83)
            lo,hi=nextafter(float(lr),-inf),nextafter(float(hr),inf)
            assert Fraction(lo)<=lr and Fraction(hi)>=hr
            print(repr(lo),repr(hi),file=f)
    return selected,bank_ids
if __name__=='__main__':
    sels,keys=build()
    print(len(sels),'slabs;',len(keys),'banks; removing slab 74 rejected.')
