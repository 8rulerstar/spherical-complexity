import os
import sys, subprocess
if os.getloadavg()[0]>=8: sys.exit("load >= 8")
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
import argparse, hashlib, math, time
from fractions import Fraction
import numpy as np
from scipy.special import ndtr, owens_t
import iv, jet
from iv import IV
from jet import Jet

# Do not use bare floating 1/3 or 1/6 as exact Taylor coefficients.
def logj(a):
    return a.compose(lambda x,n: [iv.log(x)]+[
        (x**i).recip()*iv.const(Fraction((-1)**(i+1),i)) for i in range(1,n+1)])
def phij(a):
    def coeff(x,n):
        f=iv.phi(x)
        H=[IV(np.ones_like(x.lo)),x]
        for i in range(1,n):
            H.append(x*H[-1]-i*H[-2])
        return [iv.Phi(x)]+[f*H[i-1]*iv.const(Fraction((-1)**(i-1),math.factorial(i)))
                             for i in range(1,n+1)]
    return a.compose(coeff)
def integrate(p,ds,nv,K):
    names=jet.idx(nv,K)[0]
    out=[p]
    for key in names[1:]:
        i=next(i for i,x in enumerate(key) if x)
        low=list(key)
        low[i]-=1
        out.append(ds[i].coef(low)/float(key[i]))
    return Jet(out,nv,K)
Jet.log=logj
Jet.Phi=phij
Jet.integrate=staticmethod(integrate)
