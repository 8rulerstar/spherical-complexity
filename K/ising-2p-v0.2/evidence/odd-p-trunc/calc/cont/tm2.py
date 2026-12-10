# Two-variable Taylor models of order 2 on a box, expanded at the box centre:
#   f(qc+dq, ec+de) in  sum_{|a|<=2} c_a dq^a1 de^a2 + R   for all |dq|<=hq, |de|<=he
# (c_a narrow intervals, R interval; vectorized over boxes).  Products send degree 3-4 terms to R via their box ranges;
# composition g(f) = sum_{j<=2} g^(j)(a0)/j! t^j + [g'''(range f)/6] range(t)^3, t=f-a0 (Lagrange);
# Phi2(h,k,r) by the 3-variable 2nd-order Taylor expansion at a float point + 3rd-order Lagrange term with
# derivative ranges from certify-even jet.py (Jet.Phi2, order 3, over the range box of (h,k,r)).
# This avoids the dependency blow-up of box-range jets (natural interval evaluation of 6x6 inverses).
import numpy as np, iv
from iv import IV
from jet import Jet
MON=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
POS={m:i for i,m in enumerate(MON)}
def _z(sh): return IV(np.zeros(sh))
class TM2:
    __slots__=('c','R','hq','he')
    def __init__(s,c,R,hq,he): s.c=c; s.R=R; s.hq=hq; s.he=he
    @staticmethod
    def var(i,ctr,h,hq,he):
        sh=np.shape(ctr); c=[IV(np.asarray(ctr,float))]+[_z(sh) for _ in range(5)]
        c[1+i]=IV(np.ones(sh)); return TM2(c,_z(sh),hq,he)
    def _mr(s,a):   # range of dq^a1 de^a2 over the box
        a1,a2=a; Dq=IV(-s.hq,s.hq); De=IV(-s.he,s.he)
        r=IV(np.ones_like(s.hq))
        for _ in range(a1): r=r*Dq
        for _ in range(a2): r=r*De
        if a1%2==0 and a2%2==0: r=IV(np.maximum(r.lo,0.0),r.hi)
        return r
    def _lift(s,v):
        if isinstance(v,TM2): return v
        v=iv._iv(v); sh=s.hq.shape; z=_z(sh)
        return TM2([v+z]+[z]*5,z,s.hq,s.he)
    def prange(s):
        r=s.c[0]
        for i in range(1,6): r=r+s.c[i]*s._mr(MON[i])
        return r
    def range(s): return s.prange()+s.R
    def __add__(f,g):
        g=f._lift(g); return TM2([x+y for x,y in zip(f.c,g.c)],f.R+g.R,f.hq,f.he)
    __radd__=__add__
    def __neg__(f): return TM2([-x for x in f.c],-f.R,f.hq,f.he)
    def __sub__(f,g): return f+(-f._lift(g))
    def __rsub__(f,g): return f._lift(g)+(-f)
    def __mul__(f,g):
        if not isinstance(g,TM2):
            g=iv._iv(g); return TM2([x*g for x in f.c],f.R*g,f.hq,f.he)
        c=[None]*6; R=f.R*g.prange()+g.R*f.prange()+f.R*g.R
        for i,a in enumerate(MON):
            for j,b in enumerate(MON):
                p=f.c[i]*g.c[j]; m=(a[0]+b[0],a[1]+b[1])
                if m in POS: k=POS[m]; c[k]=p if c[k] is None else c[k]+p
                else: R=R+p*f._mr(m)
        return TM2(c,R,f.hq,f.he)
    __rmul__=__mul__
    def sqr(f): return f*f
    def compose(f,dfun):
        """dfun(A,K) -> [g^(j)(A)/j!]_{j<=K} (interval over A)."""
        a0=0.5*(f.c[0].lo+f.c[0].hi); a0=np.where(np.isfinite(a0),a0,0.0)
        d=dfun(IV(a0),2); d3=dfun(f.range(),3)[3]
        t=f-IV(a0)
        res=f._lift(d[0])+t*d[1]+t.sqr()*d[2]
        tr=t.range(); res.R=res.R+d3*(tr*tr*tr)
        return res
    def recip(f): return f.compose(lambda A,K: [((-1)**j)*(A**(j+1)).recip() for j in range(K+1)])
    def __truediv__(f,g):
        if not isinstance(g,TM2): return f*iv._iv(g).recip()
        return f*g.recip()
    def __rtruediv__(f,g): return f._lift(g)*f.recip()
    def _jet1(f,name):
        def d(A,K):
            j=getattr(Jet.var(0,A,1,K),name)(); return [j.c[i] for i in range(K+1)]
        return f.compose(d)
    def log(f): return f._jet1('log')
    def exp(f): return f._jet1('exp')
    def sqrt(f): return f._jet1('sqrt')
    def Phi(f): return f._jet1('Phi')
    def phi(f): return (f.sqr()*(-0.5)).exp()*iv.INV_SQRT_2PI
def _phi2_taylor(fs,fun):
    """fun(list of 3 Jets) -> Jet ; multivariate Taylor of order 2 at the float centre + order-3 Lagrange term."""
    f0=fs[0]
    x0=[np.where(np.isfinite(0.5*(f.c[0].lo+f.c[0].hi)),0.5*(f.c[0].lo+f.c[0].hi),0.0) for f in fs]
    Jc=fun([Jet.var(i,IV(x0[i]),3,2) for i in range(3)])
    Jr=fun([Jet.var(i,fs[i].range(),3,3) for i in range(3)])
    T=[fs[i]-IV(x0[i]) for i in range(3)]; Tr=[t.range() for t in T]
    from jet import idx
    L,pos,_=idx(3,2); res=f0._lift(_z(f0.hq.shape))
    for k,al in enumerate(L):
        term=f0._lift(Jc.c[k])
        for i in range(3):
            for _ in range(al[i]): term=term*T[i]
        res=res+term
    L3,pos3,_=idx(3,3); R=_z(f0.hq.shape)
    for k,al in enumerate(L3):
        if sum(al)!=3: continue
        m=Jr.c[k]
        for i in range(3):
            for _ in range(al[i]): m=m*Tr[i]
        R=R+m
    res.R=res.R+R
    return res
def Phi2(h,k,r): return _phi2_taylor([h,k,r],lambda X: Jet.Phi2(X[0],X[1],X[2]))
def Phi2_grad(h,k,r):
    sq=(1.0-r.sqr()).sqrt()
    return h.phi()*((k-r*h)/sq).Phi(), k.phi()*((h-r*k)/sq).Phi()
TM2.Phi2=staticmethod(Phi2); TM2.Phi2_grad=staticmethod(Phi2_grad)
