# Independent implementation (does not import survey/calc).
# Model: H = H_2 + H_p, H_k = beta_k N^{-(k-1)/2} sum_{|I|=k} J_I x_I, beta_2^2=c, beta_p^2=p!(1-c)/2,
# so xi(q) = (c q^2 + (1-c) q^p)/2.  Local maxima: h_i = x_i d_iH >= b.
# Coordinates (y2,yp) = (H_2/N, H_p/N); e=y2+yp, r=2*y2+p*yp.  Annealed:
#   Sigma(e) = log2 + sup_{y2} { J((r-b)/sqrt(xi')) - y2^2/c - yp^2/(1-c) },
#   J(u) = sup_m inf_lam [lam^2/2 - lam*m + log Phi(lam+u-m)]   (computed numerically; no closed form used).
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.special import log_ndtr
LOG2=np.log(2.0)
def mills(x):  # phi(x)/Phi(x), stable
    x=np.asarray(x,float); return np.exp(-0.5*x*x-0.5*np.log(2*np.pi)-log_ndtr(x))
def bisect_dec(fun, lo, hi, it=200):
    """root of a decreasing function on [lo,hi] (vectorized, arrays broadcast)."""
    lo=np.array(lo,float)+0*np.asarray(hi,float); hi=np.array(hi,float)+0*lo
    for _ in range(it):
        mid=0.5*(lo+hi); v=fun(mid); pos=v>0
        lo=np.where(pos,mid,lo); hi=np.where(pos,hi,mid)
        if np.all(hi-lo<=1e-15*np.maximum(1,np.abs(lo))): break
    return 0.5*(lo+hi)
def inner_lam(u,m):
    """argmin_lam L(lam,m)=lam^2/2-lam*m+logPhi(lam+u-m); L convex; dL = lam-m+mills(lam+u-m) increasing."""
    B=u+1.0/np.maximum(u,1e-3)+12.0
    return bisect_dec(lambda l: -(l-m+mills(l+u-m)), m-B, m+0.0)
def J_full(u):
    """returns J(u), lam*, m* for u>0 (vectorized). Outer: f(m)=min_lam L concave, f'(m)=-lam*-mills(lam*+u-m)."""
    u=np.asarray(u,float)
    fp=lambda m: (lambda l: -l-mills(l+u-m))(inner_lam(u,m))
    m=bisect_dec(fp, -4.0+0*u, 4.0+0*u)
    l=inner_lam(u,m)
    J=l*l/2-l*m+log_ndtr(l+u-m)
    return J,l,m
def J(u): return J_full(u)[0]
def Jprime(u):  # envelope: dJ/du = mills(lam*+u-m*)
    _,l,m=J_full(u); return mills(l+u-m)
def xis(c,p):
    xi=0.5; xi1=c+(1-c)*p/2; xi2=c+(1-c)*p*(p-1)/2; return xi,xi1,xi2
def opt_y2(e,c,p,b=0.0):
    """mixed case 0<c<1: maximize over y2 (yp=e-y2). returns y2*, value(without log2)."""
    _,a,_=xis(c,p); e=np.asarray(e,float)
    ymax=(p*e-b)/(p-2)   # r>b  <=> y2<ymax
    def dobj(y2):
        yp=e-y2; u=(2*y2+p*yp-b)/np.sqrt(a)
        return Jprime(u)*(2-p)/np.sqrt(a) - 2*y2/c + 2*yp/(1-c)
    y2=bisect_dec(dobj, ymax-20.0, ymax-1e-12)
    yp=e-y2; u=(2*y2+p*yp-b)/np.sqrt(a)
    return y2, J(u)-y2*y2/c-yp*yp/(1-c)
def Sigma(e,c,p,b=0.0):
    e=np.asarray(e,float)
    if c>=1.0:  # SK: H=H_2, r=2e, xi'=1
        return LOG2+J((2*e-b)/1.0)-e*e
    if c<=0.0:  # pure p: r=p e, xi'=p/2, Var(H)/N=1/2
        return LOG2+J((p*e-b)/np.sqrt(p/2))-e*e
    return LOG2+opt_y2(e,c,p,b)[1]
def spectral(e,c,p,b=0.0):
    """ybar, V_y, D under the Palm tilt at energy e. y = h^{(2)}/sqrt(c)."""
    _,a,_=xis(c,p)
    if c>=1.0: y2=e; u=(2*e-b)
    else:
        y2=opt_y2(e,c,p,b)[0]; yp=e-y2; u=(2*y2+p*yp-b)/np.sqrt(a)
    _,l,m=J_full(u)
    # tilted g_i: N(l,1) truncated below at m-u ; centered var:
    tt=l-(m-u); sm=mills(tt); Vg=1-sm*(tt+sm)
    ybar=2*y2/np.sqrt(c); Vy=1-(c/a)*(1-Vg)
    return ybar,Vy,ybar+Vy-2,Vg,l,m
