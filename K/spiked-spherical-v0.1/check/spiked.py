"""Annealed exponent and an upper bound on the typical exponent, spiked 2+p spherical model.
f(u) = noise(u) + r2 m^2 + rp m^p, noise covariance xi(q)/N, xi = c q^2 + b q^p, b = 1-c, m = <u,v>, |u|=|v|=1.
Marks at u, per component k in {2,p}: value y_k (var beta_k), slope z_k towards v (var k beta_k), sum z_k = -S'(m) t.
Typical disorder has noise_k(v) = o(1) for each k, and v does not depend on u, so by Markov
  typical exponent <= sup over marks of (annealed integrand with noise_k(v)=0 imposed).
Floating point only, no certificate."""
import numpy as np
from scipy.optimize import minimize
def Phi(x):
    x=abs(x)
    if x<=2: return x*x/4-.5
    s=np.sqrt(x*x-4); return x*x/4-.5-(x*s/4-np.log((x+s)/2))
def prec(k,m,pinned):
    """precision of (y,z) in units of beta_k; pinned: with noise_k(v)=0 imposed."""
    t2=1-m*m
    if not pinned: return np.diag([1.,1./k])
    a=np.array([m**k,k*m**(k-1)*np.sqrt(t2)]); C=np.diag([1.,float(k)])
    P=np.linalg.inv(np.block([[C,a[:,None]],[a[None,:],np.ones((1,1))]]))
    return P[:2,:2]
def expo(m,c,p,r2,rp,E=None,pinned=False):
    b=1-c; t=np.sqrt(1-m*m); A=2*c+p*b; B=2*c+p*(p-1)*b
    S=r2*m**2+rp*m**p; dS=2*r2*m+p*rp*m**(p-1); zt=-dS*t
    base=.5*np.log(1-m*m)+.5*np.log(np.e*B/A)
    P2=prec(2,m,pinned)/c if c>0 else None; Pp=prec(p,m,pinned)/b
    def val(y2,yp,z2):
        w=0.
        if c>0: v2=np.array([y2,z2]); w+=v2@P2@v2
        vp=np.array([yp,zt-z2]); w+=vp@Pp@vp
        return base-.5*w+Phi((2*(y2+r2*m**2)+p*(yp+rp*m**p))/np.sqrt(B))
    if c==0:
        if E is not None: return val(0,E-S,0),(0,E-S,0)
        f=lambda q:-val(0,q[0],0); X=[[s] for s in(-1,0.,1)]; un=lambda q:(0,q[0],0)
    elif E is not None:
        f=lambda q:-val(q[0],E-S-q[0],q[1]); X=[[s*(E-S),zt*2*c/A] for s in(.2,.6,1)]; un=lambda q:(q[0],E-S-q[0],q[1])
    else:
        f=lambda q:-val(*q); X=[[s,s,zt*2*c/A] for s in(-.7,0.,.7)]; un=lambda q:tuple(q)
    best=min((minimize(f,x,method='BFGS') for x in X),key=lambda r:r.fun)
    return -best.fun,un(best.x)
