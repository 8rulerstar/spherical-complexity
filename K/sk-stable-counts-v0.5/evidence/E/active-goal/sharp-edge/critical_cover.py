"""Re-evaluate the actual critical energy slice and both overlap endpoints with Arb."""
from pathlib import Path
from fractions import Fraction as F
import csv
import importlib.util
import sys

root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'map'))
import alternate as mid
spec=importlib.util.spec_from_file_location('critical_central',root/'map/center/recheck.py')
center=importlib.util.module_from_spec(spec)
spec.loader.exec_module(center)

tlo,thi=F('1.08816636721850'),F('1.08816636721861')
elo,ehi=F('.6721329758808'),F('.6721329758810')
def pivot(t):
    mills=center.density(t)/center.C(t)
    return (t+mills)*(1-mills)-1
assert pivot(center.rat(tlo))<0<pivot(center.rat(thi))
T=center.rat(tlo).union(center.rat(thi))
mills=center.density(T)/center.C(T)
m=T+mills
v=1-mills*m
assert v + mills*(m*m-v)>0
assert center.rat(elo)<m/2<center.rat(ehi)
assert center.accepted(tlo,thi)
data=list(csv.reader((root/'map/middle-boxes.csv').open()))[1:]
parts=sorted((r for r in data if F(r[0])<=elo and ehi<=F(r[1])),key=lambda r:F(r[2]))
def covers(rows):
    return bool(rows) and F(rows[0][2])==F('.1') and F(rows[-1][3])==F('.998') and all(F(a[3])==F(b[2]) for a,b in zip(rows,rows[1:]))
assert len(parts)==160 and covers(parts)
assert not covers(parts[:70]+parts[71:])
checks=[mid.recheck([str(elo),str(ehi),*r[2:]]) for r in parts]
assert len(checks)==160 and max(x[1] for x in checks)<0
r=parts[len(parts)//2]
trials=[mid.A(x) for x in r[4:8]]
trials[0]+=4
bad=mid.rectangle((elo,ehi,F(r[2]),F(r[3]),trials))
assert not bad<0 and bad>0
_,_,_,rate=center.fields(center.S([T],prec=1))
hamming=rate[0]/2-mid.entropy(mid.A('.001'))
assert hamming>mid.A('.054')
print('critical mean-shift and depth brackets',tlo,thi,elo,ehi)
print('central Taylor verifier accepted all |q| <= .1')
print('whole middle |q| in [.1,.998], boxes',len(parts),'leaves',sum(x[0] for x in checks),'largest upper',max(x[1] for x in checks))
print('deleted cell rejected; changed shift upper',bad)
print('outer Hamming margin',hamming)
