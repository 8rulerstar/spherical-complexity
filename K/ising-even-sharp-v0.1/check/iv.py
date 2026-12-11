# Vectorized outward-rounded interval arithmetic (numpy float64).
# Rigor basis: IEEE-754 correctly rounded +,-,*,/,sqrt (numpy ufuncs, no FMA contraction), then one nextafter step outward.
# exp, log, atan, Phi (normal cdf), Owen T, Phi2 are built ONLY from these operations with explicit truncation bounds
# (no libm transcendental is trusted).  Decimal constants (0.9, ...) enter through const() which brackets the real number.
import numpy as np
from fractions import Fraction
INF=np.inf
def dn(x): return np.nextafter(x,-INF)
def up(x): return np.nextafter(x,INF)

class IV:
    __slots__=('lo','hi')
    def __init__(s,lo,hi=None):
        lo=np.asarray(lo,dtype=float)
        hi=lo if hi is None else np.asarray(hi,dtype=float)
        s.lo,s.hi=np.broadcast_arrays(lo,hi)
    # --- arithmetic ---
    def __add__(a,b):
        if _isjet(b): return NotImplemented
        b=_iv(b); return IV(dn(a.lo+b.lo),up(a.hi+b.hi))
    __radd__=__add__
    def __neg__(a): return IV(-a.hi,-a.lo)
    def __sub__(a,b):
        if _isjet(b): return NotImplemented
        b=_iv(b); return IV(dn(a.lo-b.hi),up(a.hi-b.lo))
    def __rsub__(a,b): return _iv(b)-a
    def __mul__(a,b):
        if _isjet(b): return NotImplemented
        b=_iv(b)
        p1=a.lo*b.lo; p2=a.lo*b.hi; p3=a.hi*b.lo; p4=a.hi*b.hi
        lo=np.minimum(np.minimum(p1,p2),np.minimum(p3,p4)); hi=np.maximum(np.maximum(p1,p2),np.maximum(p3,p4))
        return IV(dn(lo),up(hi))
    __rmul__=__mul__
    def recip(a):
        # invalid (interval contains 0) -> NaN, which makes every later test fail (NaN>0 is False)
        bad=(a.lo<=0)&(a.hi>=0)
        with np.errstate(divide='ignore',invalid='ignore'):
            lo=np.where(bad,np.nan,dn(1.0/np.where(bad,1.,a.hi))); hi=np.where(bad,np.nan,up(1.0/np.where(bad,1.,a.lo)))
        return IV(lo,hi)
    def __truediv__(a,b):
        if _isjet(b): return NotImplemented
        return a*_iv(b).recip()
    def __rtruediv__(a,b): return _iv(b)*a.recip()
    def sqr(a):
        l2=a.lo*a.lo; h2=a.hi*a.hi
        lo=np.where((a.lo<=0)&(a.hi>=0),0.0,dn(np.minimum(l2,h2)))
        return IV(lo,up(np.maximum(l2,h2)))
    def __pow__(a,n):
        assert isinstance(n,int) and n>=0
        r=IV(np.ones_like(a.lo)); b=a
        if n%2==0 and n>0: return a.sqr()**(n//2)
        while n:
            if n&1: r=r*b
            n>>=1
            if n: b=b*b
        return r
    def abs(a):
        lo=np.where((a.lo<=0)&(a.hi>=0),0.0,np.minimum(np.abs(a.lo),np.abs(a.hi)))
        return IV(lo,np.maximum(np.abs(a.lo),np.abs(a.hi)))
    def __getitem__(s,i): return IV(s.lo[i],s.hi[i])
    def width(s): return s.hi-s.lo
    def mid(s): return 0.5*(s.lo+s.hi)
    def hull(a,b): b=_iv(b); return IV(np.minimum(a.lo,b.lo),np.maximum(a.hi,b.hi))
    def __repr__(s): return f"IV({s.lo},{s.hi})"
    @property
    def shape(s): return s.lo.shape

def _isjet(x): return hasattr(x,'nv') or hasattr(x,'R')
def _iv(x): return x if isinstance(x,IV) else IV(x)
def const(s):
    """Interval containing the real number given as a decimal string / Fraction / int."""
    F=Fraction(s); f=float(F)
    lo=f if Fraction(f)<=F else float(dn(f)); hi=f if Fraction(f)>=F else float(up(f))
    return IV(lo,hi)
def sqrt(a):
    bad=a.lo<0
    with np.errstate(invalid='ignore'):
        return IV(np.where(bad,np.nan,dn(np.sqrt(a.lo))),np.where(bad,np.nan,up(np.sqrt(a.hi))))

PI=IV(3.141592653589793,float(up(3.141592653589793)))      # float(pi) < pi < next float
LN2=IV(0.6931471805599453,float(up(0.6931471805599453)))    # float(ln2) < ln2 < next float
assert Fraction(3.141592653589793)<Fraction('3.14159265358979323846264338327950288') <Fraction(float(up(3.141592653589793)))
assert Fraction(0.6931471805599453)<Fraction('0.693147180559945309417232121458176568')<Fraction(float(up(0.6931471805599453)))
INV_SQRT_2PI=sqrt(2*PI).recip()
INV_2PI=(2*PI).recip()

# ---------- exp ----------
_FACT_INV=[None]*30
_f=Fraction(1)
for _k in range(30):
    _FACT_INV[_k]=const(Fraction(1)/_f); _f*=(_k+1)
def _exp_pt(x):
    """enclosure of exp(x) for float array x (|x|<700)."""
    x=np.asarray(x,float)
    under=x<-700
    x=np.where(x<700,x,np.nan)               # overflow -> NaN
    x=np.where(under,-700.0,x)               # exp(x)<=exp(-700) handled below
    n=np.nan_to_num(np.rint(x/0.6931471805599453))
    r=IV(x)-IV(n)*LN2                        # |r| <= 0.35
    K=18
    s=_FACT_INV[K]
    for k in range(K-1,-1,-1): s=s*r+_FACT_INV[k]
    ra=np.maximum(np.abs(r.lo),np.abs(r.hi))
    rem=up(1.5*(IV(ra)**(K+1)).hi*float(_FACT_INV[K+1].hi))  # e^{|r|}<=1.5 for |r|<=0.36
    rem=up(rem*1.0000001)
    lo=dn(s.lo-rem); hi=up(s.hi+rem)
    lo=np.ldexp(lo,n.astype(int)); hi=np.ldexp(hi,n.astype(int))
    return np.where(under,0.0,lo), hi
def exp(a):
    a=_iv(a); l,_=_exp_pt(a.lo); _,h=_exp_pt(a.hi); return IV(l,h)
# ---------- log ----------
def _log_pt(x):
    x=np.asarray(x,float)
    x=np.where(x>0,x,np.nan)                 # invalid -> NaN
    m,k=np.frexp(x)                          # x=m 2^k, m in [0.5,1)
    big=m<0.7071067811865476
    m=np.where(big,2*m,m); k=np.where(big,k-1,k)   # m in [0.7071,1.4142)
    z=(IV(m)-1.0)/(IV(m)+1.0)               # |z|<=0.1716
    z2=z.sqr(); N=13
    s=const(Fraction(1,2*N+1))
    for j in range(N-1,-1,-1): s=s*z2+const(Fraction(1,2*j+1))
    s=2*(s*z)
    za=np.maximum(np.abs(z.lo),np.abs(z.hi))
    rem=(2*(IV(za)**(2*N+3))/float(2*N+3)/(1-const("0.1716").sqr())).hi
    s=IV(dn(s.lo-rem),up(s.hi+rem))
    return s+IV(k.astype(float))*LN2
def log(a):
    a=_iv(a); return IV(_log_pt(a.lo).lo,_log_pt(a.hi).hi)
# ---------- atan (|a|<=1) ----------
def _atan_pt(x):
    x=IV(np.asarray(x,float))
    for _ in range(2): x=x/(1.0+sqrt(1.0+x.sqr()))   # atan(x)=2 atan(x/(1+sqrt(1+x^2)))
    x2=x.sqr(); N=14
    s=const(Fraction((-1)**N,2*N+1))
    for j in range(N-1,-1,-1): s=s*x2+const(Fraction((-1)**j,2*j+1))
    s=s*x
    xa=np.maximum(np.abs(x.lo),np.abs(x.hi))
    rem=up((IV(xa)**(2*N+3)).hi/(2*N+3))
    return IV(dn(s.lo-rem),up(s.hi+rem))*4.0
# ---------- normal pdf / cdf ----------
def phi(a):
    return exp(-0.5*_iv(a).sqr())*INV_SQRT_2PI
def _Phi_pt(x):
    """enclosure of Phi(x), float array x."""
    x=np.asarray(x,float); out_lo=np.empty_like(x); out_hi=np.empty_like(x)
    mid=np.abs(x)<=8.0
    if np.any(mid):
        xm=IV(x[mid]); x2=xm.sqr()
        t=xm; s=xm; N=160
        for n in range(1,N+1):
            t=t*x2/float(2*n+1); s=s+t
        # tail: next term ratios <= x^2/(2N+3) <= 64/323 < 1/5
        ta=np.maximum(np.abs(t.lo),np.abs(t.hi)); rho=64.0/(2*N+3)
        rem=up(ta*rho/(1-rho)*1.0001)
        s=IV(dn(s.lo-rem),up(s.hi+rem))
        v=phi(IV(x[mid]))*s+0.5
        out_lo[mid]=np.maximum(v.lo,0.0); out_hi[mid]=np.minimum(v.hi,1.0)
    tail=~mid
    if np.any(tail):
        xa=np.abs(x[tail]); X=IV(xa); f=phi(X)
        lo_t=f*X/(1.0+X.sqr()); hi_t=f/X        # x phi/(1+x^2) <= 1-Phi(x) <= phi/x  (x>0)
        neg=x[tail]<0
        out_lo[tail]=np.where(neg,lo_t.lo,dn(1.0-hi_t.hi)); out_hi[tail]=np.where(neg,hi_t.hi,up(1.0-lo_t.lo))
    return out_lo,out_hi
def Phi(a):
    a=_iv(a); l,_=_Phi_pt(a.lo); _,h=_Phi_pt(a.hi); return IV(l,h)
# ---------- Owen T and bivariate normal cdf ----------
def _T_small(h,a):
    """T(h,a) for float arrays h, a with |a|<=1 (Owen 1956 series, alternating; tail bound by next term)."""
    H=IV(h); A=IV(a); x=0.5*H.sqr()
    pj=exp(-x); B=1.0-pj                       # B_j = 1 - e^{-x} sum_{i<=j} x^i/i!
    A2=A.sqr(); ap=A                           # a^{2j+1}
    s=B*ap; J=80
    for j in range(1,J+1):
        pj=pj*x/float(j); B=B-pj; ap=ap*A2
        term=B*ap/float(2*j+1)
        s=s-term if j%2 else s+term
    pj=pj*x/float(J+1); B=B-pj
    Bhi=np.minimum(np.maximum(B.hi,0.0),1.0); aa=np.maximum(np.abs(A.lo),np.abs(A.hi))
    rem=(IV(Bhi)*(IV(aa)**(2*J+3))/float(2*J+3)).hi
    s=IV(dn(s.lo-rem),up(s.hi+rem))
    return (_atan_pt(a)-s)*INV_2PI
def _T_pt(h,a):
    """T(h,a), float arrays, any real a.  |a|>1: T(h,a)=sgn(a)[Phi(h)/2+Phi(|a|h)/2-Phi(h)Phi(|a|h)-T(|a|h,1/|a|)]."""
    h=np.asarray(h,float); a=np.asarray(a,float); h,a=np.broadcast_arrays(h,a)
    lo=np.empty(h.shape); hi=np.empty(h.shape)
    sm=np.abs(a)<=1.0
    if np.any(sm):
        v=_T_small(h[sm],a[sm]); lo[sm]=v.lo; hi[sm]=v.hi
    bg=~sm
    if np.any(bg):
        aa=np.abs(a[bg]); hb=h[bg]
        g=IV(aa)*IV(hb)                        # |a| h (rounded): use monotonicity in this argument below
        Ph=Phi(IV(hb))
        # f(g)=Phi(g)/2-Phi(h)Phi(g)=Phi(g)(1/2-Phi(h)) monotone in g; T(g,1/a) decreasing in |g|; enclose over the interval g
        Pg=Phi(g); part=Pg*(0.5-Ph)
        ia=IV(1.0)/IV(aa)
        gl=np.minimum(np.abs(g.lo),np.abs(g.hi)); gl=np.where((g.lo<=0)&(g.hi>=0),0.0,gl); gh=np.maximum(np.abs(g.lo),np.abs(g.hi))
        # T(g,b) increasing in b>=0, decreasing in |g|
        Tlo=_T_small(gh,ia.lo).lo; Thi=_T_small(gl,np.minimum(ia.hi,1.0)).hi
        v=0.5*Ph+part-IV(Tlo,Thi)
        sg=np.sign(a[bg])
        lo[bg]=np.where(sg>0,v.lo,-v.hi); hi[bg]=np.where(sg>0,v.hi,-v.lo)
    return IV(lo,hi)
def _T_iv(h,A):
    """T(h, A) for float h and interval A: T increasing in a."""
    return IV(_T_pt(h,A.lo).lo,_T_pt(h,A.hi).hi)
def _Phi2_pt(h,k,r):
    """P(X<=h,Y<=k), corr r, float arrays, |r|<1, h,k != 0.  Owen: Phi2 = Phi(h)/2+Phi(k)/2-T(h,a_h)-T(k,a_k)-beta."""
    h,k,r=np.broadcast_arrays(np.asarray(h,float),np.asarray(k,float),np.asarray(r,float))
    H=IV(h);K=IV(k);R=IV(r)
    sq=sqrt(1.0-R.sqr())
    ah=(K-R*H)/(H*sq); ak=(H-R*K)/(K*sq)
    beta=np.where((h<0)!=(k<0),0.5,0.0)
    v=0.5*Phi(H)+0.5*Phi(K)-_T_iv(h,ah)-_T_iv(k,ak)-beta
    return IV(np.maximum(v.lo,0.0),np.minimum(v.hi,1.0))
def Phi2(h,k,r):
    """enclosure over interval inputs (Phi2 increasing in h, k, r).  Endpoints at 0 are nudged by 1e-300 (Phi2 continuous, monotone)."""
    h=_iv(h);k=_iv(k);r=_iv(r)
    def nz(x,d): return np.where(x==0.0,d,x)
    lo=_Phi2_pt(nz(h.lo,-1e-300),nz(k.lo,-1e-300),r.lo).lo
    hi=_Phi2_pt(nz(h.hi,1e-300),nz(k.hi,1e-300),r.hi).hi
    return IV(lo,hi)
