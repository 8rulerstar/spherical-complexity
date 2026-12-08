from pathlib import Path
from decimal import Decimal as D
from flint import arb as A
from global_box import check
import sys
base=Path(__file__).parent
def rows(f):return [v.split() for v in f.read_text().splitlines()]
t=sorted((p.read_text().split() for p in base.glob('tile-*.log')),key=lambda x:D(x[1]))
assert len(t)==102 and D(t[0][1])==D('.01') and D(t[-1][2])==D('.98') and all(D(l[2])==D(r[1]) for l,r in zip(t,t[1:]))
assert all(x[0]=='PASS' and int(x[4])==int(x[3])*2-1 for x in t)
used=set(k for x in t for k in x[6:])
print('banks',len(used),'single-sign integrals',2*sum(len(rows(base/f'integrals-{k}.txt')) for k in used),flush=True)
for log in ('independent-early.log','translated-early.log','independent-translation.log'):
    p=base/log
    if not p.exists() or len(rows(p))!=len(t):
        if '--complete' in sys.argv:raise ValueError(log)
        continue
    rr=sorted(rows(p),key=lambda s:D(s[0]))
    assert all(D(x[1])==D(y[0]) and D(x[2])==D(y[1]) for x,y in zip(t,rr))
    print(log,'nodes',sum(int(y[2 if len(y)==3 else 3]) for y in rr),flush=True)
print('primary nodes',sum(int(x[4]) for x in t),'leaves',sum(int(x[3]) for x in t),flush=True)
p=next(x for x in t if D(x[1])==D('.89'))
ans=check('.895','.895',p[6:],A('-.0005'))
assert not ans[0]
print('computed failed margin target -.0005 at q=.895',ans,flush=True)
