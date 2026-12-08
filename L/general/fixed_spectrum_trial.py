"""Numerical diagnostic only. Trial inter-direction correlations at a fixed typical spectrum."""
import math
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import roots_legendre


def evaluate(p,u,q,panels):
    m=(2+u)/(1+u); s=2-m; k=m-1
    z=m*u*(1+2*(p-1)*u/p)/(2+p*u)
    v,w=roots_legendre(panels)
    knots=[0.,s/4,s,4*s,.1,.5,math.pi]
    theta=np.concatenate([(a+b)/2+(b-a)*v/2 for a,b in zip(knots,knots[1:])])
    weights=np.concatenate([(b-a)*w/2 for a,b in zip(knots,knots[1:])])
    d=4*np.sin(theta/2)**2
    rho=weights*(2/math.pi)*np.sin(theta)**2
    mu=weights*(2*s/math.pi)*np.cos(theta/2)**2/(s*s+k*d)
    f=mu/rho
    assert abs(sum(mu)-1)<1e-10 and abs(sum(mu*d)-s)<1e-10
    Q=1-q*q; b=u/p; kper=q**(p-1)
    plane=np.array([[b*(1+q**p), u*kper*math.sqrt(Q)],
                    [u*kper*math.sqrt(Q),u*(1-q**p+(p-1)*Q*q**(p-2))]])
    plane_inv=np.linalg.inv(plane)

    def evaluate_trial(args,ret=False):
        # Solve dimensionless intercept by monotonicity, enforcing overlap exactly.
        off=args[0]*d/s+args[1]*d*d/s
        def corr(a):
            h=(a+off)*s**3*f
            return h/(.5+np.hypot(.5,h))
        B=1.
        while mu@corr(B)<q or mu@corr(-B)>q:B*=2
        a=brentq(lambda a:mu@corr(a)-q,-B,B,xtol=1e-13)
        t=corr(a)
        if np.max(abs(t))>=1:return 1e10
        I1=mu@(d*t);I2=mu@(d*d*t);long=s*q-I1
        perp=s-long*long/Q
        cross=I2-2*s*I1+s*s*q+q*long*long/Q
        y=np.array([z,-long/math.sqrt(Q)])
        gain=z*z/b+long*long/(Q*u)-y@plane_inv@y
        gain+=-.5*math.log1p(-kper*kper)+(kper*cross-kper*kper*perp)/(u*(1-kper*kper))
        entropy=.5*(rho@np.log1p(-t*t));excess=gain+entropy
        return (excess,gain,entropy,args,a) if ret else -excess/s**3

    candidates=[minimize(evaluate_trial,start,method='Nelder-Mead',
                         options={'maxiter':700,'xatol':1e-6,'fatol':1e-10}) for start in [[0,0],[1e3,1e3],[-1e3,1e3]]]
    best=min(candidates,key=lambda r:r.fun)
    return evaluate_trial(best.x,True)


if __name__=='__main__':
    for n in [64,96]:
        e,g,h,b,a=evaluate(12,.004,.75,n)
        print(f'{n} Gauss nodes per panel: trial excess {e:.14g}; jet gain {g:.15g}; entropy {h:.15g}; slopes {b}; intercept {a}')
