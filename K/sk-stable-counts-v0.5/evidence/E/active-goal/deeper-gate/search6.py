import sys
import numpy as np
from scipy.optimize import minimize
from higher import evaluate
e=float(sys.argv[1])
par=np.array([.047,.549,.0845,-.01465,-.124,0.,0.])
step=np.array([.008,.004,.004,.001,.008,.0004,.00010])
target=float(sys.argv[2])
cache={}
def loss(z,ret=False):
    b,v,c3,c4,a,c5,c6=par+step*z
    if not (.0001<b<.16 and .45<v<.65 and c4<-.002 and -.25<a<.1 and abs(c5)<.02 and abs(c6)<.005):return .01
    qs=[.16,.4,.60,.70,.77,.84,.90,.94,.965]
    try:J,s=evaluate(e,b,v,c3,c4,a,qs,shape5=c5,shape6=c6)
    except (ValueError,AssertionError):return .1
    r=np.array([c[0] for c in s])
    if np.any(~np.isfinite(r)):return .030
    vK=1-v/2-a*2*e+a*a;bh=(1-a*a)/2;off=-a*np.sqrt(v);d=np.sqrt(v)*(2*e-2*a)
    coeff=-v+(bh*d*d-2*off*d*v+vK*v*v)/(4*(vK*bh-off**2))
    penalty=max(max(r),target-J,(coeff+.0005)*.025)
    if ret:return J,coeff,r
    return penalty
simplex=np.vstack([np.zeros(7),np.eye(7)])
opt=minimize(loss,np.zeros(7),method='Nelder-Mead',options={'initial_simplex':simplex,'maxiter':440,'xatol':.002,'fatol':2e-8})
print(e,par+step*opt.x,opt.fun,opt.nfev,loss(opt.x,True),flush=True)
