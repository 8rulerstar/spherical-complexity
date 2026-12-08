"""Unboxed stationary-point enclosures and search radius comparisons."""
import csv, math, sys
from fractions import Fraction as F
from pathlib import Path
from flint import arb, arb_mat, ctx
import numpy as np
from scipy.optimize import least_squares
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path.insert(0,str(E/'correction/cover'))
import controls,slab,replay,alternate as alt,contact
from pair import evaluate,one,solve

def enclose(e,q,eps,kernel):
    contact.block=kernel
    ee,r,h=map(replay.rat,(e,q,eps))
    roots=list(slab.try_par(e,q,eps))
    def gradient(z):
        val,grad=contact.rates(z,r,ee)
        return val[0]+2*z[3]*h,[v[0]+(2*h if j==3 else 0) for j,v in enumerate(grad)]
    vec=lambda z:arb_mat([[y] for y in z])
    for _ in range(3):
        adjust=contact.Hess(roots,r,ee)[0].solve(vec(gradient(roots)[1]))
        roots=[(y-adjust[i,0]).mid() for i,y in enumerate(roots)]
    rad=arb('2e-15')
    box=[y+(-rad).union(rad) for y in roots]
    Pm=contact.Hess(roots,r,ee)[0].inv()
    res=Pm*vec(gradient(roots)[1]);Lm=arb_mat(np.eye(4,dtype=int).tolist())-Pm*contact.Hess(box,r,ee)[0]
    assert all(abs(res[i,0])+rad*sum(abs(Lm[i,j]) for j in range(4))<rad for i in range(4))
    assert box[3]<0
    return box,gradient(box)[0]-2*replay.J(e,eps)

def bounded(e,q,eps,cap):
    m=one(e,eps)[-1];l,g=one(e,eps)[:2]
    def eq(x):
        return evaluate(x,q,e,m)[0]
    # Use only the allowed side g<=0; no artificial box on shifts or l.
    initial=[e,e,l,max(g,-0.9*cap)]
    sol=least_squares(eq,initial,bounds=([-np.inf,-np.inf,-np.inf,-cap],[np.inf,np.inf,np.inf,0.]),xtol=1e-14,ftol=1e-14,gtol=1e-14,max_nfev=500)
    return sol.x,max(abs(eq(sol.x)))

def bounds(x):
    return (math.nextafter(float(x.lower()),-math.inf),math.nextafter(float(x.upper()),math.inf))

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    ctx.prec=158;ctx.cap=6
    base=contact.block
    with (P/'saddles.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e','q','slack','row','gamma_lo','gamma_hi','Delta_lo','Delta_hi','box6_residual','box24_residual','unboxed_residual'))
        for et in ['.70','.745','.75']:
            for qt in ['-.98','.98']+(['.83'] if et=='.75' else []):
                for eps in ['0','.01']:
                    e,q,p=map(F,(et,qt,eps));ef,qf,pf=map(float,(e,q,p))
                    x6,r6=bounded(ef,qf,pf,6.);x24,r24=bounded(ef,qf,pf,24.)
                    _,_,sj,_,_,M=one(ef,pf)
                    xx=solve(qf,ef,M,x24)
                    err=max(abs(evaluate(xx,qf,ef,M)[0]))
                    assert max(r6,r24,err)<1.e-9
                    assert max(abs(x6-xx))<1.e-8 and max(abs(x24-xx))<1.e-8
                    both=[]
                    for key,kernel in [('owen',base),('sine',alt.block)]:
                        x,d=enclose(e,q,p,kernel)
                        both.append(d)
                        assert x[3]>arb('-.4') and x[3]<0
                        if qt=='.83':assert d>arb('.00398')
                        else:assert d<0
                        w.writerow((et,qt,eps,key,*bounds(x[3]),*bounds(d),r6,r24,err))
                    assert both[0].overlaps(both[1])
                    print(et,qt,eps,sj,both[1], 'gamma',x[3],flush=True)
    contact.block=base
    bad,r=bounded(.75,.98,.01,.10)
    assert r>1e-3 and abs(bad[3]+.10)<1e-10
    print('box g in [-.10,0] at .75,.98,.01 FAIL: stationarity residual',r,flush=True)
