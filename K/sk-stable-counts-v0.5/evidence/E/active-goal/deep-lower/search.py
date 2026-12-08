"""Search row skewness and variance jointly with a single spectral diagonal gate."""
import itertools
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize
from rayleigh import evaluate

qs=[.25,.5,.65,.75,.83,.9,.95]
@lru_cache(None)
def value(e,b,v,c3,c4,a):
    if b<.00005 or b>.13 or c3<-.03 or c3>.14 or c4>=-.001 or c4<-.045 or a<-.22 or a>.11 or v<.44 or v>.61:
        return .25
    try:J,z=evaluate(e,b,v,c3,c4,a,qs)
    except (ValueError,AssertionError):return .25
    exc=np.array([r[0] for r in z])
    if np.isnan(exc).any():return .25
    return max(np.max(exc),.001-J)

if __name__=='__main__':
    import sys
    e=float(sys.argv[1]);b0,v0,c30,c40,a0=map(float,sys.argv[2:])
    par=[b0,v0,c30,c40,a0]
    scale=np.array([.015,.009,.01,.003,.018])
    def f(z):return value(e,*(par+z*scale))
    init=np.vstack([np.zeros(5),np.eye(5)])
    fit=minimize(f,np.zeros(5),method='Nelder-Mead',options=dict(initial_simplex=init,maxiter=250,xatol=.003,fatol=1e-6))
    best=par+fit.x*scale
    print(e,best,fit.fun,fit.nfev,flush=True)
    for mode in ('leg','lag'):
        J,z=evaluate(e,*best,[.03,.1,.2,.3,.4,.5,.6,.65,.7,.75,.80,.85,.88,.9,.92,.94,.96,.98],mode)
        print(mode,J,[round(r[0],8) for r in z],flush=True)
