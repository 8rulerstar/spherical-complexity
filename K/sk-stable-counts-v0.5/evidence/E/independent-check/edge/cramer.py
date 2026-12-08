"""Adaptive search for the multiplier conjugate to the cross-row field C."""
import csv,math,sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import log_ndtr
from scipy.optimize import brentq
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parents[1]/'pair'))
from pair import one,solve

def natural(e,q,p):
    l,g,_,_,_,M=one(e,p);z,y,l,g=solve(q,e,M,[e,e,l,g])
    return (z,y,l,g)
def stats(z,r,l,g):
    u=1+r;v=1-r
    return (z+u*l)/(1-2*g*u),u/(2*(1-2*g*u)),v/(2*(1-2*g*v))
def integrals(par,gamma):
    mu,vi,vc=par
    def fn(c):
        logden=-c*c/(2*vc)+log_ndtr((mu-c)/math.sqrt(vi))
        plus=math.exp(logden+gamma*c);minus=math.exp(logden-gamma*c)
        return np.array([plus+minus,c*(plus-minus)])
    Z,D=quad_vec(fn,0,np.inf,epsrel=2.e-13,epsabs=1.e-15)[0]
    return math.log(Z),D/Z
def work():
    with (P/'bridge-search.csv').open('w') as f:
        wr=csv.writer(f)
        wr.writerow(['e','q','eps','block_corr','ell','block_mean','gamma6','gamma12','adaptive_radius','gamma_star','mean_at_6','score_6','score_12','score_adaptive'])
        for q in [-.98,.98]:
            z,y,l,g=natural(.75,q,.01)
            for r,z0 in [(q,z),(-q,y)]:
                par=stats(z0,r,l,g);w=(1+r)/2
                Z0=integrals(par,0)[0]
                for ell in [0.,.001,.003]:
                    c=ell/w
                    def deriv(t):return integrals(par,t)[1]-c
                    def clipped(cap):
                        if deriv(cap)<=0:return cap
                        if deriv(-cap)>=0:return -cap
                        return brentq(deriv,-cap,cap,xtol=3e-14)
                    cap=6
                    while deriv(cap)<0 or deriv(-cap)>0:cap*=2
                    star=clipped(cap);t6=clipped(6.);t12=clipped(12.)
                    def objective(t):
                        return c*t-(integrals(par,t)[0]-Z0)
                    assert abs(deriv(star))<1.e-10
                    if ell==.003 and r<0:assert t6==6 and star>12 and objective(star)>objective(t6)+.3
                    if ell==0:assert star==0
                    wr.writerow([.75,q,.01,r,ell,c,t6,t12,cap,star,deriv(6.)+c,objective(t6),objective(t12),objective(star)])
                    print(q,r,ell,'mean',c,'adaptive cap',cap,'gamma',star,'score',objective(star),'clipped-score loss',objective(star)-objective(t6),flush=True)
if __name__=='__main__':work()
