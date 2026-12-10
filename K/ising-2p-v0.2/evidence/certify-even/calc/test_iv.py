# Consistency tests of iv.py against scipy (floating point; not part of the proof).
import numpy as np, iv
from scipy.special import ndtr, owens_t
from scipy.stats import multivariate_normal
import math, sys
rng=np.random.default_rng(1)
x=rng.uniform(-30,30,2000); e=iv.exp(iv.IV(x)); ref=np.exp(x)
print("exp contains:",np.all((e.lo<=ref*(1+1e-15))&(e.hi>=ref*(1-1e-15))), "relw",np.max((e.hi-e.lo)/ref))
x=np.exp(rng.uniform(-20,20,2000)); l=iv.log(iv.IV(x)); ref=np.log(x)
print("log contains:",np.all((l.lo<=ref+1e-15*abs(ref)+1e-300)&(l.hi>=ref-1e-15*abs(ref))), "w",np.max(l.hi-l.lo))
x=rng.uniform(-1,1,500); a=iv._atan_pt(x); print("atan:",np.max(np.abs(a.mid()-np.arctan(x))),np.max(a.width()))
x=rng.uniform(-10,10,2000); P=iv.Phi(iv.IV(x)); ref=ndtr(x)
print("Phi:",np.max(np.abs(P.mid()-ref)),np.max(P.width()), "contains",np.all((P.lo<=ref+1e-16)&(P.hi>=ref-1e-16)))
h=rng.uniform(-3,3,400); a=rng.uniform(-5,5,400); T=iv._T_pt(h,a); ref=owens_t(h,a)
print("T:",np.max(np.abs(T.mid()-ref)),np.max(T.width()))
h=rng.uniform(-2.5,2.5,300); k=rng.uniform(-2.5,2.5,300); r=rng.uniform(-0.999,0.999,300)
P2=iv._Phi2_pt(h,k,r)
ref=np.array([multivariate_normal(mean=[0,0],cov=[[1,rr],[rr,1]]).cdf([hh,kk]) for hh,kk,rr in zip(h[:60],k[:60],r[:60])])
print("Phi2 vs mvn (60):",np.max(np.abs(P2.mid()[:60]-ref)),np.max(P2.width()))
# Owen formula vs numerical integration Phi(h)Phi(k)+int_0^r phi2
from scipy.integrate import quad
def ref2(hh,kk,rr):
    f=lambda s: np.exp(-(hh*hh-2*s*hh*kk+kk*kk)/(2*(1-s*s)))/(2*np.pi*np.sqrt(1-s*s))
    return ndtr(hh)*ndtr(kk)+quad(f,0,rr,epsabs=1e-15,epsrel=1e-14,limit=200)[0]
d=max(abs(P2.mid()[i]-ref2(h[i],k[i],r[i])) for i in range(300)); print("Phi2 vs quad (300):",d)
