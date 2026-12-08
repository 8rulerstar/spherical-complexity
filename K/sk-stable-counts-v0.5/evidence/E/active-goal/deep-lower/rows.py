import numpy as np
from scipy.optimize import minimize
from profile import compute
import sys
qs=[.48,.65,.75,.82,.88,.92,.95,.97]
def candidate(e,pars,details=False):
    b,c3,c4=pars
    if not (1e-5<b<.15 and .005<c3<.16 and -.055<c4<-.001):return .2
    try: J,z=compute(e,b,c3,c4,qs,sv=.00025)
    except (AssertionError,ValueError):return .15
    if details:return J,[(q,round(r[0],8),round(r[1],3)) for q,r in zip(qs,z)]
    if any(np.isnan(r[0]) for r in z):return .1
    if any(r[1]>0 for r in z):return .02+max(0,max(r[1] for r in z))*.01
    return max(.00035-J,max(r[0] for r in z))
if __name__=='__main__':
    e=float(sys.argv[1]);s=np.array([.035,.045,-.012]);ds=np.array([.012,.008,.002])
    r=minimize(lambda z:candidate(e,s+z*ds),[0,0,0],method='Nelder-Mead',options={'initial_simplex':np.vstack([np.zeros(3),np.eye(3)]),'maxiter':210,'xatol':1e-3,'fatol':1e-7})
    p=s+r.x*ds;print(e,list(p),r.fun,candidate(e,p,True),flush=True)
