# Route (B)+Parisi: typical count of stable states at energy e is at most the quenched
# number of ALL configurations with component energies y=(y2,yp), y2+yp=e.
# Upper bound of that quenched entropy:  s_up(y) = inf_{b2,bp} [ P(b2,bp) - b2*y2 - bp*yp ],
# P = Parisi functional (k-RSB trial, any trial is an upper bound of F) for
#   xi_b(q) = b2^2 c q^2/2 + bp^2 (1-c) q^p/2.
# Compare with the y-conditioned annealed exponent Sig(e;y2) = log2 + J(u) - y2^2/c - yp^2/(1-c).
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'..','..','annealed','calc'))
import core   # read-only import
LOG2=np.log(2.0)
GH_X,GH_W=np.polynomial.hermite_e.hermegauss(120); GH_W=GH_W/GH_W.sum()   # E f(z), z~N(0,1)

def xi_fns(b2,bp,c,p):
    xi =lambda q: b2*b2*c*q**2/2+bp*bp*(1-c)*q**p/2
    xi1=lambda q: b2*b2*c*q+bp*bp*(1-c)*p*q**(p-1)/2
    th =lambda q: q*xi1(q)-xi(q)
    return xi,xi1,th

def logcosh(x):
    x=np.abs(x); return x+np.log1p(np.exp(-2*x))-LOG2

def parisi_krsb(b2,bp,c,p,qs,ms):
    """qs: 0=q0<q1<...<qk<1 (list without 0 and 1), ms: m_0<...<m_{k-1} in (0,1] for intervals
    [0,q1),[q1,q2),...,[q_{k-1},q_k); last interval [q_k,1] has m=1. Recursion by Gauss-Hermite."""
    xi,xi1,th=xi_fns(b2,bp,c,p)
    Q=[0.0]+list(qs)+[1.0]; M=list(ms)+[1.0]
    k=len(qs)
    # last level (m=1) integrates exactly: log cosh(h) + (xi'(1)-xi'(q_k))/2
    tail=(xi1(1.0)-xi1(Q[k]))/2
    # fields h = sum_{l<k} z_l sqrt(xi'(Q[l+1])-xi'(Q[l])); recursion over levels l=k-1..0
    sds=[np.sqrt(max(xi1(Q[l+1])-xi1(Q[l]),0.0)) for l in range(k)]
    # build nested via function on grid of h values (1-d since only sum matters)
    def X_level(l,h):
        if l==k: return logcosh(h)+tail
        hh=h[...,None]+sds[l]*GH_X
        v=X_level(l+1,hh)
        m=M[l]
        mx=v.max(axis=-1,keepdims=True)
        return (mx[...,0]+np.log((GH_W*np.exp(m*(v-mx))).sum(-1))/m)
    if k==0: X0=logcosh(0.0)+tail
    else: X0=X_level(0,np.array(0.0))
    pen=0.5*sum(M[l]*(th(Q[l+1])-th(Q[l])) for l in range(k+1))
    return LOG2+float(X0)-pen

def _unpack(z,k):
    sg=lambda t: 1/(1+np.exp(-np.clip(t,-40,40)))
    qs=np.sort(sg(z[:k]))*(1-1e-9)               # increasing in (0,1)
    ms=np.sort(sg(z[k:2*k]))                     # increasing in (0,1]
    ms=np.maximum(ms,1e-4)
    return qs,ms

def F_up(b2,bp,c,p,k=1,x0=None):
    """min over k-RSB trials (each value is a valid upper bound of F by the Parisi formula)."""
    best=(parisi_krsb(b2,bp,c,p,[],[]),None)     # RS q=0 (= annealed)
    if k==0: return best
    f=lambda z: parisi_krsb(b2,bp,c,p,*_unpack(z,k))
    starts=[x0] if x0 is not None else []
    rng=np.random.default_rng(0)
    for _ in range(4): starts.append(rng.normal(0,1.5,2*k))
    for z0 in starts:
        r=minimize(f,z0,method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-13,maxiter=4000))
        if np.isfinite(r.fun) and r.fun<best[0]: best=(r.fun,r.x)
    return best

def s_up(y2,yp,c,p,k=1):
    """inf_{b2,bp} [F_up - b2 y2 - bp yp]."""
    memo={}
    def g(bb):
        b2,bp=bb
        val,x=F_up(b2,bp,c,p,k,memo.get('x'))
        if x is not None: memo['x']=x
        return val-b2*y2-bp*yp
    # start from annealed Legendre point: F_ann = log2 + b2^2 c/4 + bp^2 (1-c)/4 -> b2=2y2/c, bp=2yp/(1-c)
    r=minimize(g,[2*y2/c,2*yp/(1-c)],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-10,maxiter=600))
    return r.fun,r.x

def Sig_y(e,y2,c,p):
    _,a,_=core.xis(c,p); yp=e-y2; u=(2*y2+p*yp)/np.sqrt(a)
    if u<=0: return -np.inf
    return LOG2+float(core.J(u))-y2*y2/c-yp*yp/(1-c)
