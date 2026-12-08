"""Check coverage and method use from rational interval endpoints."""
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal as D
from pathlib import Path
import csv

ROOT=Path(__file__).absolute().parent.parent/'strong-lower'
def audit(rows,need):
    pos=F(0)
    for row in rows:
        left,right=F(row['q_lo']),F(row['q_hi'])
        if left!=pos or right<=left or D(row['upper'])>=0: return False
        if (row['method']=='curvature')!=(right<=F('.02')): return False
        pos=right
    return pos==F('.998') and len(rows)==need


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for name,n in (('primary',791),('replay',798)):
        with (ROOT/f'altered-{name}.csv').open() as f: rows=list(csv.DictReader(f))
        assert audit(rows,n)
        cut=next(i for i,r in enumerate(rows) if r['method']=='quartic')
        assert not audit(rows[:cut]+rows[cut+1:],n-1)
        print(name,'full range',Counter(r['method'] for r in rows),'weakened cover with one quartic cell removed fails')
    with (ROOT/'arb-replay.csv').open() as f: aux=list(csv.DictReader(f))
    assert len(aux)==768 and all(int(r['leaves'])>=1 for r in aux)
    print('extra Arb evaluator',sum(int(r['leaves']) for r in aux),'leaves on',len(aux),'input intervals')
