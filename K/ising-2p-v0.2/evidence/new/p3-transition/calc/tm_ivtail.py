# Interval version of the Phi2 tail bound of certify-even/calc/tm.py:_Phi2 (tm.py:104-108 uses a float power with a 1.000001
# margin). Identical series part; the tail K^2/(2pi) rho^{n+1}/((n+1)(1-|r|)) is computed with outward-rounded IV operations.
# The package file is NOT modified: importing this module replaces TM.Phi2 in this process only (kTM.py, env TM_IVTAIL=1).
import numpy as np, iv, tm
from iv import IV
from tm import TM
from math import factorial
def _Phi2_iv(h,k,r):
    n=h.n
    assert np.all(np.abs(r.a[0].lo)<1e-300) and np.all(np.abs(r.a[0].hi)<1e-300)
    r=TM([r._z()]+r.a[1:],r.R,r.n,r.Q)
    S=h._lift(IV(0.0)); Hh=[h._lift(IV(1.0)),h]; Hk=[k._lift(IV(1.0)),k]
    for j in range(1,n): Hh.append(h*Hh[j]-Hh[j-1]*float(j)); Hk.append(k*Hk[j]-Hk[j-1]*float(j))
    rp=r
    for j in range(1,n+1):
        S=S+rp*Hh[j-1]*Hk[j-1]*(1.0/factorial(j))
        if j<n: rp=rp*r
    P=h.Phi()*k.Phi()+h.phi()*k.phi()*S
    rr=r.range(); rmax=np.maximum(np.abs(rr.lo),np.abs(rr.hi))
    rho=TM([r._z()]+r.a[1:],r.R,r.n,r.Q).poly_range(start=1)+(r.X()**n)*r.R
    rhomax=np.maximum(np.abs(rho.lo),np.abs(rho.hi))
    assert np.all(rmax<1)
    K=IV(tm.CRAMER_K); RH=IV(rhomax); pw=RH
    for _ in range(n): pw=pw*RH                                   # rho^{n+1}, outward rounded
    den=IV(float(n+1))*(IV(1.0)-IV(rmax))
    assert np.all(den.lo>0)
    B=(K*K*iv.INV_2PI*pw*den.recip()).hi
    P.R=P.R+IV(-B,B)
    return P
TM.Phi2=staticmethod(_Phi2_iv)
