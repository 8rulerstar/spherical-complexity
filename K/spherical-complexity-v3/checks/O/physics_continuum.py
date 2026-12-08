"""Galerkin evaluation of the continuous KDK stationary action in a monotone overlap coordinate.

Here q=Q*t. The upper overlap Q and the shape of x(q) are varied; the response r(q),
the inverse temperature, and the stability are eliminated. Finite polynomial truncation
is a numerical approximation to the physical equations, not a probabilistic bound.
"""
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander
from numpy.polynomial import Legendre
from scipy.linalg import solve
from physics_hierarchy import A,B,f,fp,fpp


@lru_cache(maxsize=None)
def bases(panels,order,r_order):
    u,w=leggauss(panels)
    t=(u+1)/2
    w=w/2
    v=legvander(u,panels-1)
    iv=np.array([(Legendre.basis(i).integ()(1)-Legendre.basis(i).integ()(u))/2
                 for i in range(panels)]).T
    tail=solve(v.T,iv.T).T   # integrate interpolated polynomial from each node to 1
    poly=legvander(2*t*t-1,max(order,r_order))
    xbasis=t[:,None]**3*poly[:,:order]
    rbasis=t[:,None]*poly[:,:r_order]
    rdot=np.array([poly[:,i]+4*t*t*Legendre.basis(i).deriv()(2*t*t-1)
                   for i in range(r_order)]).T
    return t,w,tail,xbasis,rbasis,rdot


def continuum(E,z,r_order=7,panels=48,state=False):
    Q=z[0]
    t,w,integ,xb,rb,drb=bases(panels,len(z)-1,r_order)
    x=xb@z[1:]
    q=Q*t
    wx=w*x
    d=Q*fpp(q)
    # Basis vectors for the response are e0 (diagonal) and r_i(t); r_i(1)=1.
    re=np.r_[0.,np.ones(r_order)]
    ed=np.r_[1.,np.zeros(r_order)]
    rv=np.c_[np.zeros(len(t)),rb]
    drv=np.c_[np.zeros(len(t)),drb]
    def outer(v): return np.outer(v,v)
    lastc=1-Q
    lastf=A-fp(Q)
    lc=lastc+integ@(x*Q)
    lf=lastf+integ@(x*d)
    lastR=ed-re
    lr=lastR[None,:]+integ@(x[:,None]*drv)
    ld=np.log(lastc/lastf)+w@(Q/lc-d/lf)
    # Hierarchical trace of (F'/C)*R^2, differentiated at the cumulative eigenvalues.
    ratio=lf/lc
    mult=w*(d*lc-Q*lf)/lc**2
    term=lastf/lastc*outer(lastR)+lr.T@(mult[:,None]*lr)
    cross=drv.T@((w*ratio)[:,None]*lr)
    term+=cross+cross.T
    # Row sums follow by integrating x against derivatives in overlap space.
    b2=1-f(Q)+wx@(fp(q)*Q)
    kw=A*ed-fp(Q)*re+wx@(fp(q)[:,None]*drv+d[:,None]*rv)
    cross=drv.T@((wx*fpp(q))[:,None]*rv)
    rr=B*outer(ed)-fpp(Q)*outer(re)+cross+cross.T+rv.T@((wx*36*q**3*Q)[:,None]*rv)
    K=np.block([[np.atleast_2d(b2),kw[None,:]],[kw[:,None],rr+term]])
    # Only columns for beta and the diagonal response enter the radial contraction.
    cols=solve(K,np.eye(K.shape[0])[:,:2],assume_a='sym')
    u=cols[1,0]*E
    v=cols[1,1]
    mu=-u/(v-1/(2*B))
    # Continue the smooth bulk saddle from contact through trial iterates. The
    # branch endpoint comes independently from the supersymmetric formula, and
    # the final radial mark is checked against the semicircle edge in the grid.
    if E<=1.67730909850353 or mu.real<=2*np.sqrt(B):
        omega=(np.log(B)-1)/2+mu**2/(4*B)
        sector='bulk'
    else:
        disc=np.sqrt(u*u+4*v*(1-v*B))
        gs=[(u+disc)/(2*(1-v*B)),(u-disc)/(2*(1-v*B))]
        g=next(s for s in gs if s.real>0 and s.real<=1/np.sqrt(B)+1e-9)
        mu=g*B+1/g
        omega=B*g*g/2-np.log(g)
        sector='gapped'
    lift=cols@np.array([E,mu])
    val=omega+(1+ld-E*lift[0]-mu*lift[1])/2
    if state: return val,mu,sector,lift
    return val


def polish(E,seed,r_order,panels,iterations=8):
    """Stationary Newton iterations with a finite-step Hessian and residual line search."""
    z=np.array(seed,dtype=float)
    eye=np.eye(len(z))
    def gradient(v):
        return np.array([continuum(E,v+1j*1e-15*e,r_order,panels).imag/1e-15 for e in eye])
    for _ in range(iterations):
        g=gradient(z)
        if np.max(abs(g))<1e-14: break
        h=2e-5
        H=np.array([(gradient(z+h*e)-gradient(z-h*e))/(2*h) for e in eye]).T
        H=(H+H.T)/2
        dz=np.linalg.lstsq(H,g,rcond=1.e-12)[0]
        nr=np.max(abs(g))
        for j in range(12):
            v=z-dz/2**j
            if not 0<v[0]<.6: continue
            gg=gradient(v)
            if np.max(abs(gg))<nr:
                z=v
                break
        else: break
    return z,np.max(abs(gradient(z))),continuum(E,z,r_order,panels,state=True)


