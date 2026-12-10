# Truncated multivariate Taylor jets with interval coefficients ("Taylor arithmetic over a box").
# A jet of order K in nv variables over a box X stores, for every multi-index |alpha|<=K, an interval that contains
# (d^alpha f)(x)/alpha! for EVERY x in X.  All rules below are pointwise identities at each x, evaluated in interval
# arithmetic, so the enclosure property is preserved.  Constant coefficient = range enclosure over X.
import itertools, numpy as np
from math import factorial
import iv
from iv import IV
_IDX={}
def idx(nv,K):
    key=(nv,K)
    if key not in _IDX:
        L=[t for t in itertools.product(range(K+1),repeat=nv) if sum(t)<=K]
        L.sort(key=lambda t:(sum(t),[-x for x in t]))
        pos={t:i for i,t in enumerate(L)}
        mult=[(i,j,pos[tuple(a+b for a,b in zip(L[i],L[j]))]) for i in range(len(L)) for j in range(len(L)) if sum(L[i])+sum(L[j])<=K]
        _IDX[key]=(L,pos,mult)
    return _IDX[key]

class Jet:
    __slots__=('c','nv','K')
    def __init__(s,c,nv,K): s.c=c; s.nv=nv; s.K=K
    @staticmethod
    def const(v,nv,K,n=None):
        v=iv._iv(v); L,_,_=idx(nv,K)
        z=IV(np.zeros_like(v.lo))
        return Jet([v]+[z]*(len(L)-1),nv,K)
    @staticmethod
    def var(i,box,nv,K):
        """variable x_i over the interval box (IV)."""
        L,pos,_=idx(nv,K); j=Jet.const(box,nv,K)
        if K>=1:
            e=[0]*nv; e[i]=1; j.c=list(j.c); j.c[pos[tuple(e)]]=IV(np.ones_like(box.lo))
        return j
    def _lift(s,b):
        if isinstance(b,Jet): return b
        return Jet.const(b,s.nv,s.K)
    def trunc(s,K):
        if K>=s.K: return s
        L,_,_=idx(s.nv,s.K); L2,pos2,_=idx(s.nv,K)
        c=[None]*len(L2)
        for i,t in enumerate(L):
            if sum(t)<=K: c[pos2[t]]=s.c[i]
        return Jet(c,s.nv,K)
    def __add__(a,b):
        b=a._lift(b); K=min(a.K,b.K); a=a.trunc(K); b=b.trunc(K)
        return Jet([x+y for x,y in zip(a.c,b.c)],a.nv,K)
    __radd__=__add__
    def __neg__(a): return Jet([-x for x in a.c],a.nv,a.K)
    def __sub__(a,b): return a+(-a._lift(b))
    def __rsub__(a,b): return a._lift(b)+(-a)
    def __mul__(a,b):
        if not isinstance(b,Jet):
            b=iv._iv(b); return Jet([x*b for x in a.c],a.nv,a.K)
        K=min(a.K,b.K); a=a.trunc(K); b=b.trunc(K)
        L,_,mult=idx(a.nv,K)
        out=[None]*len(L)
        for i,j,k in mult:
            p=a.c[i]*b.c[j]
            out[k]=p if out[k] is None else out[k]+p
        return Jet(out,a.nv,K)
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Jet): return a*iv._iv(b).recip()
        return a*b.recip()
    def __rtruediv__(a,b): return a._lift(b)*a.recip()
    def sqr(a): return a*a
    def compose(a,derivs):
        """f(a) given derivs(A0,K) -> [f^(j)(A0)/j!, j=0..K] (intervals over the range A0 of a)."""
        d=derivs(a.c[0],a.K)
        t=Jet([IV(np.zeros_like(a.c[0].lo))]+a.c[1:],a.nv,a.K)   # a - a0
        res=Jet.const(d[0],a.nv,a.K); pw=None
        for j in range(1,a.K+1):
            pw=t if pw is None else pw*t
            res=res+pw*d[j]
        return res
    def recip(a):
        return a.compose(lambda A,K: [(-1)**j*(A**(j+1)).recip() if j%2==0 else -((A**(j+1)).recip()) for j in range(K+1)])
    def exp(a):
        return a.compose(lambda A,K: [iv.exp(A)*iv.const(1)/float(factorial(j)) for j in range(K+1)])
    def log(a):
        return a.compose(lambda A,K: [iv.log(A)]+[((A**j).recip())*(1.0/j)*(1 if j%2 else -1) for j in range(1,K+1)])
    def sqrt(a):
        def d(A,K):
            s=iv.sqrt(A); out=[s]; coef=1.0; Ar=A.recip()
            from fractions import Fraction
            cf=Fraction(1)
            for j in range(1,K+1):
                cf=cf*(Fraction(1,2)-(j-1))/j
                out.append(s*(Ar**j)*iv.const(cf))
            return out
        return a.compose(d)
    def Phi(a):
        def d(A,K):
            out=[iv.Phi(A)]; ph=iv.phi(A)
            He=[iv.IV(np.ones_like(A.lo)),A]          # probabilists' Hermite He_n(A), natural extension
            for n in range(1,K): He.append(A*He[n]-He[n-1]*float(n))
            for j in range(1,K+1): out.append(ph*He[j-1]*((-1)**(j-1)/float(factorial(j))))
            return out
        return a.compose(d)
    def phi(a): return (a.sqr()*(-0.5)).exp()*iv.INV_SQRT_2PI
    def partial(s,i):
        """d/dx_i as a jet of order K-1."""
        L,pos,_=idx(s.nv,s.K); L2,pos2,_=idx(s.nv,s.K-1)
        c=[None]*len(L2)
        for t,j in pos2.items():
            u=list(t); u[i]+=1; c[j]=s.c[pos[tuple(u)]]*float(u[i])
        return Jet(c,s.nv,s.K-1)
    @staticmethod
    def integrate(P0,D,nv,K):
        """jet of order K with range P0 and gradient jets D[i] (order K-1)."""
        L,pos,_=idx(nv,K); c=[None]*len(L); c[0]=P0
        for k,t in enumerate(L):
            if k==0: continue
            i=next(ii for ii in range(nv) if t[ii]>0)
            u=list(t); u[i]-=1
            L2,pos2,_=idx(nv,K-1); c[k]=D[i].c[pos2[tuple(u)]]*(1.0/t[i])
        return Jet(c,nv,K)
    def coef(s,t):
        L,pos,_=idx(s.nv,s.K); return s.c[pos[tuple(t)]]

def Phi2(h,k,r):
    """Jet of Phi2(h,k;r).  Range from monotonicity (iv.Phi2); higher coefficients from
    dPhi2 = phi(h)Phi((k-rh)/sqrt(1-r^2)) dh + phi(k)Phi((h-rk)/sqrt(1-r^2)) dk + phi2(h,k;r) dr."""
    nv,K=h.nv,min(h.K,k.K,r.K)
    P0=iv.Phi2(h.c[0],k.c[0],r.c[0])
    if K==0: return Jet([P0],nv,0)
    h1,k1,r1=h.trunc(K-1),k.trunc(K-1),r.trunc(K-1)
    sq=(1.0-r1.sqr()).sqrt()
    Fh=h1.phi()*((k1-r1*h1)/sq).Phi(); Fk=k1.phi()*((h1-r1*k1)/sq).Phi()
    Fr=((h1.sqr()-2.0*r1*h1*k1+k1.sqr())*(-0.5)/(1.0-r1.sqr())).exp()*iv.INV_2PI/sq
    D=[Fh*h.partial(i)+Fk*k.partial(i)+Fr*r.partial(i) for i in range(nv)]
    return Jet.integrate(P0,D,nv,K)
def Phi2_grad(h,k,r):
    """(Phi2_h, Phi2_k) as jets."""
    sq=(1.0-r.sqr()).sqrt()
    return h.phi()*((k-r*h)/sq).Phi(), k.phi()*((h-r*k)/sq).Phi()

Jet.Phi2=staticmethod(Phi2)
Jet.Phi2_grad=staticmethod(Phi2_grad)
