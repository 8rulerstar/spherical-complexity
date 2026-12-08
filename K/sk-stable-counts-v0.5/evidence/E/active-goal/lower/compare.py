"""Consistency of endpoint summaries, tube coverage and accepted overlap partitions."""
from fractions import Fraction as F
from pathlib import Path
import csv,gzip
P=Path(__file__).absolute().parent
def read(prefix):
    with (P/(prefix+'-bounds.csv')).open() as f:rows=list(csv.DictReader(f))
    with gzip.open(P/(prefix+'-boxes.csv.gz'),'rt') as f:boxes=list(csv.DictReader(f))
    assert len(rows)==20
    for row in rows:
        panels=[b for b in boxes if (b['family'],b['side'])==(row['family'],row['side'])]
        assert len(panels)==int(row['panels']) and float(row['tail_upper'])<0
        lo=F(0)
        for p in panels:
            assert F(p['q_lo'])==lo<F(p['q_hi']) and float(p['upper'])<0
            lo=F(p['q_hi'])
        assert lo==F(row['tail_q']) and float(row['J_lo'])>0
    return rows
a,b=map(read,('primary','replay'))
for x,y in zip(a,b):
    assert (x['family'],x['side'])==(y['family'],y['side'])
    assert max(F(x['J_lo']),F(y['J_lo']))<=min(F(x['J_hi']),F(y['J_hi']))
end=F('.74574')
for left,right in zip(a[::2],a[1::2]):
    assert left['family']==right['family'] and F(left['e'])<=end<F(right['e'])
    end=F(right['e'])
assert end==F('.7507')
print('[구간산술 인증] Endpoint counts',len(a),len(b),'panel counts',sum(int(q['panels']) for q in a),sum(int(q['panels']) for q in b),'attained endpoints',end)
