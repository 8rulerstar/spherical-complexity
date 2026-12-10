# Univariate Taylor models in q on X=[0,Q] expanded at q=0 with SCALED remainder:
#   f(q) in sum_{k<=n} a_k q^k + q^{n+1} R   for all q in [0,Q]   (a_k, R intervals; vectorized over parameter boxes).
# Every coefficient is also valid uniformly over the parameter (tau) box carried in the interval arrays.
import numpy as np, iv
from iv import IV
from math import factorial
from fractions import Fraction
CRAMER_K=1.0865      # |He_n(x)| <= K sqrt(n!) e^{x^2/4}, K=1.086435... (Abramowitz-Stegun 22.14.17)

class TM:
    __slots__=('a','R','n','Q')
    def __init__(s,a,R,n,Q): s.a=a; s.R=R; s.n=n; s.Q=Q
    def X(s): return IV(0.0,s.Q)
    def _z(s): return IV(np.zeros_like(s.a[0].lo))
    @staticmethod
    def var(n,Q,shape=()):
        z=IV(np.zeros(shape)); o=IV(np.ones(shape))
        return TM([z,o]+[z]*(n-1),z,n,Q)
    def _lift(s,v):
        v=iv._iv(v); z=IV(np.zeros_like(np.broadcast_to(v.lo,s.a[0].lo.shape)) if v.lo.ndim==0 else np.zeros_like(v.lo))
        v=IV(v.lo+z.lo,v.hi+z.hi)
        return TM([v]+[z]*s.n,z,s.n,s.Q)
    def poly_range(s,a=None,start=0):
        """range of sum_{k>=start} a_k X^{k-start} over X=[0,Q] (Horner; X>=0)."""
        a=s.a if a is None else a; X=s.X()
        r=a[-1]
        for k in range(len(a)-2,start-1,-1): r=r*X+a[k]
        return r
    def range(s):
        X=s.X(); return s.poly_range()+(X**(s.n+1))*s.R
    def __add__(f,g):
        if not isinstance(g,TM): g=f._lift(g)
        return TM([x+y for x,y in zip(f.a,g.a)],f.R+g.R,f.n,f.Q)
    __radd__=__add__
    def __neg__(f): return TM([-x for x in f.a],-f.R,f.n,f.Q)
    def __sub__(f,g): return f+(-(g if isinstance(g,TM) else f._lift(g)))
    def __rsub__(f,g): return f._lift(g)+(-f)
    def __mul__(f,g):
        if not isinstance(g,TM):
            g=iv._iv(g); return TM([x*g for x in f.a],f.R*g,f.n,f.Q)
        n=f.n; X=f.X()
        c=[None]*(2*n+1)
        for i in range(n+1):
            for j in range(n+1):
                p=f.a[i]*g.a[j]; c[i+j]=p if c[i+j] is None else c[i+j]+p
        high=c[2*n]
        for k in range(2*n-1,n,-1): high=high*X+c[k]
        R=high+f.R*g.poly_range()+g.R*f.poly_range()+(X**(n+1))*f.R*g.R
        return TM(c[:n+1],R,n,f.Q)
    __rmul__=__mul__
    def __truediv__(f,g):
        if not isinstance(g,TM): return f*iv._iv(g).recip()
        return f*g.recip()
    def __rtruediv__(f,g): return f._lift(g)*f.recip()
    def sqr(f): return f*f
    def compose(f,derivs):
        """g(f) with derivs(A,m) -> [g^(j)(A)/j!, j=0..m]."""
        n=f.n; a0=f.a[0]
        d=derivs(a0,n)
        dr=derivs(f.range(),n+1)[n+1]
        t=TM([f._z()]+f.a[1:],f.R,n,f.Q)         # f - f(0), = q * b(q)
        res=f._lift(d[0]); pw=None
        for j in range(1,n+1):
            pw=t if pw is None else pw*t
            res=res+pw*d[j]
        B=t.poly_range(start=1)+(f.X()**n)*f.R     # range of (f-f(0))/q
        res.R=res.R+dr*(B**(n+1))
        return res
    def recip(f): return f.compose(lambda A,m: [((-1)**j)*(A**(j+1)).recip() for j in range(m+1)])
    def exp(f): return f.compose(lambda A,m: [iv.exp(A)*(1.0/factorial(j)) for j in range(m+1)])
    def log(f): return f.compose(lambda A,m: [iv.log(A)]+[((A**j).recip())*((1 if j%2 else -1)/j) for j in range(1,m+1)])
    def sqrt(f):
        def d(A,m):
            s=iv.sqrt(A); out=[s]; Ar=A.recip(); cf=Fraction(1)
            for j in range(1,m+1):
                cf=cf*(Fraction(1,2)-(j-1))/j; out.append(s*(Ar**j)*iv.const(cf))
            return out
        return f.compose(d)
    def Phi(f):
        def d(A,m):
            out=[iv.Phi(A)]; ph=iv.phi(A)
            He=[IV(np.ones_like(A.lo)),A]
            for k in range(1,m): He.append(A*He[k]-He[k-1]*float(k))
            for j in range(1,m+1): out.append(ph*He[j-1]*((-1)**(j-1)/float(factorial(j))))
            return out
        return f.compose(d)
    def phi(f): return (f.sqr()*(-0.5)).exp()*iv.INV_SQRT_2PI

def _Phi2(h,k,r):
    """Tetrachoric series to order n in r (r(0)=0 required) + Cramer tail bound, scaled remainder."""
    n=h.n
    # caller guarantees r(0)=0 exactly (here r=sigma xi'(q)/xi'(1)); the enclosure may carry denormal rounding fuzz
    assert np.all(np.abs(r.a[0].lo)<1e-300) and np.all(np.abs(r.a[0].hi)<1e-300)
    r=TM([r._z()]+r.a[1:],r.R,r.n,r.Q)
    S=h._lift(IV(0.0)); Hh=[h._lift(IV(1.0)),h]; Hk=[k._lift(IV(1.0)),k]
    for j in range(1,n): Hh.append(h*Hh[j]-Hh[j-1]*float(j)); Hk.append(k*Hk[j]-Hk[j-1]*float(j))
    rp=r
    for j in range(1,n+1):
        S=S+rp*Hh[j-1]*Hk[j-1]*(1.0/factorial(j))
        if j<n: rp=rp*r
    P=h.Phi()*k.Phi()+h.phi()*k.phi()*S
    # tail: |phi(h)phi(k) sum_{j>n} r^j He He/j!| <= K^2/(2pi) |r|^{n+1}/((n+1)(1-|r|)),  |r|=q|rho|
    rr=r.range(); rmax=np.maximum(np.abs(rr.lo),np.abs(rr.hi))
    rho=TM([r._z()]+r.a[1:],r.R,r.n,r.Q).poly_range(start=1)+(r.X()**n)*r.R
    rhomax=np.maximum(np.abs(rho.lo),np.abs(rho.hi))
    assert np.all(rmax<1)
    B=iv.up(CRAMER_K**2*float(iv.INV_2PI.hi)*rhomax**(n+1)/((n+1)*(1-rmax))*1.000001)
    P.R=P.R+IV(-B,B)
    return P
def _Phi2_grad(h,k,r):
    sq=(1.0-r.sqr()).sqrt()
    return h.phi()*((k-r*h)/sq).Phi(), k.phi()*((h-r*k)/sq).Phi()
TM.Phi2=staticmethod(_Phi2); TM.Phi2_grad=staticmethod(_Phi2_grad)
