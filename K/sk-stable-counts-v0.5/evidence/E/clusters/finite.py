"""Certify four strictly feasible positive-margin subfamilies."""
from one import PTH,one
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_left
import csv,sys,importlib.util
src=PTH.parent/'pair-law'/'positive'
sys.path.insert(0,str(src))
sp=importlib.util.spec_from_file_location('positive_verify',src/'verify.py')
pv=importlib.util.module_from_spec(sp);sp.loader.exec_module(pv)
base=pv.base;A=base.A
def run(energy,margin):
    pv.b=A(margin)
    stats=one(energy,margin,'.001');m,v,M,l,g,s=map(pv.cv,stats)
    prm=(m,v,M,l,g,s)
    rows=[r for r in csv.DictReader((PTH/'dual.csv').open()) if float(r['e'])==float(energy) and float(r['b'])==float(margin)]
    knots=[F(r['q']) for r in rows]
    vals=[tuple(A(r[k]) for k in ('plus','minus','lam','gam')) for r in rows]
    def trial(c):
        j=bisect_left(knots,c)
        if knots[j]==c:return vals[j]
        w=pv.rat((c-knots[j-1])/(knots[j]-knots[j-1]))
        return tuple(x+w*(y-x) for x,y in zip(vals[j-1],vals[j]))
    leaves=[]
    def cover(lo,hi,central,depth=0):
        mid=(lo+hi)/2;midval=pv.rat(mid);cell=pv.rat(lo).union(pv.rat(hi))
        try:
            if central:r=2*base.upper(cell,prm,None,True,3)[2]
            else:
                x=trial(mid)
                if x[-1]>0:raise AssertionError(x)
                r=base.upper(midval,prm,x,False,1)[0]+base.upper(cell,prm,x,False,2)[1]*(cell-midval)
        except (ArithmeticError,ValueError,ZeroDivisionError):
            r=A("nan")
        if r.is_finite() and r<0:
            leaves.append((lo,hi,'curvature' if central else 'excess',float(r.upper())));return
        if depth>=30:raise RuntimeError((energy,margin,lo,hi,r))
        cover(lo,mid,central,depth+1);cover(mid,hi,central,depth+1)
    center=F('.005');upper=F('.998')
    cover(F(0),center,True)
    endpoints=[center,*[F(i,100) for i in range(1,100)],upper]
    for lo,hi in zip(endpoints,endpoints[1:]):cover(lo,hi,False)
    assert leaves[0][0]==0 and leaves[-1][1]==upper and all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
    tail=s-base.entropy((1-pv.rat(upper))/2)
    assert tail>0
    q=F('.5');xx=list(trial(q))
    baseline=base.upper(pv.rat(q),prm,xx,False,1)[0];assert baseline<0
    xx[0]+=A('.5')
    bad=base.upper(pv.rat(q),prm,xx,False,1)[0];assert bad>0
    print(energy,margin,'s',s,'leaves',len(leaves),'tail slack',tail,'q=.5 bound',baseline,'shift control FAIL',bad,flush=True)
    return [(energy,margin,*x) for x in leaves]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    with (PTH/'boxes.csv').open('w') as out:
        w=csv.writer(out);w.writerow(('e','b','q_lo','q_hi','bound_type','upper_display'))
        for energy in ('.72','.74'):
            for margin in ('.01','.093'):w.writerows(run(energy,margin))
