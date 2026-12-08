"""Validate coverage, independent directed replay subsets, and saved mutant bounds."""
import csv
from fractions import Fraction as F
from pathlib import Path
P=Path(__file__).absolute().parent
def table(f):
    with (P/f).open() as s:return list(csv.DictReader(s))
def partition(r,end):
    q=F(0)
    for t in r:
        assert q==F(t['q_lo'])<F(t['q_hi']) and F(t['upper'])<0
        q=F(t['q_hi'])
    assert q==end
p=table('altered-primary.csv');a=table('altered-replay.csv');arb=table('arb-replay.csv')
for x in (p,a):partition(x,F('.998'))
attr=lambda x:(x['method'],F(x['q_lo']),F(x['q_hi']))
part=[t for t in p if t['method']!='quadratic']
assert len(p)==791 and len(a)==798 and len(arb)==len(part)==768
assert all(attr(x)==attr(y) and int(y['leaves'])>0 for x,y in zip(part,arb))
for f in ('primary-0.06.csv','replay-0.06.csv','primary-0.075.csv'):
    partition(table(f),F('.999'))
print('altered main/alternate panels',len(p),len(a),'Arb input/leaves',len(arb),sum(int(y['leaves']) for y in arb))
