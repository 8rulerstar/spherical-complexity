# Minimal rigorous interval arithmetic on exact rationals (fractions.Fraction), endpoints rounded OUTWARD
# to the dyadic grid 2^-P after every operation. Elementary functions by series with explicit remainder bounds.
# No mpmath. Only exact rational operations are used, so every enclosure is a proof modulo bugs in this file.
from fractions import Fraction as F
import math
P=170; SC=1<<P
def _dn(x): return F(math.floor(x*SC),SC)
def _up(x): return F(math.ceil(x*SC),SC)
class I:
    __slots__=("lo","hi")
    def __init__(s,lo,hi=None):
        if hi is None: hi=lo
        lo=F(lo); hi=F(hi)
        assert lo<=hi, (lo,hi)
        s.lo=_dn(lo); s.hi=_up(hi)
    @staticmethod
    def c(x): return x if isinstance(x,I) else I(F(x))
    def __add__(s,o): o=I.c(o); return I(s.lo+o.lo,s.hi+o.hi)
    __radd__=__add__
    def __neg__(s): return I(-s.hi,-s.lo)
    def __sub__(s,o): o=I.c(o); return I(s.lo-o.hi,s.hi-o.lo)
    def __rsub__(s,o): return I.c(o)-s
    def __mul__(s,o):
        o=I.c(o); ps=(s.lo*o.lo,s.lo*o.hi,s.hi*o.lo,s.hi*o.hi); return I(min(ps),max(ps))
    __rmul__=__mul__
    def inv(s):
        assert s.lo>0 or s.hi<0, "division by interval containing 0"
        return I(1/s.hi,1/s.lo)
    def __truediv__(s,o): return s*I.c(o).inv()
    def __rtruediv__(s,o): return I.c(o)*s.inv()
    def sq(s):
        if s.lo>=0: return I(s.lo*s.lo,s.hi*s.hi)
        if s.hi<=0: return I(s.hi*s.hi,s.lo*s.lo)
        return I(0,max(s.lo*s.lo,s.hi*s.hi))
    def __pow__(s,n):
        r=I(1)
        for _ in range(n): r=r*s
        return r
    def mid(s): return (s.lo+s.hi)/2
    def width(s): return s.hi-s.lo
    def __repr__(s): return f"[{float(s.lo):.17g},{float(s.hi):.17g}]"
    def pos(s): return s.lo>0
    def neg(s): return s.hi<0
def hull(a,b): return I(min(a.lo,b.lo),max(a.hi,b.hi))
EPS=F(1,1<<(P+12))
# ---------- exp ----------
def _exp_pt(x):
    x=F(x); m=0
    while abs(x)/(1<<m) > F(1,16): m+=1
    y=x/(1<<m); s=F(0); t=F(1); n=0
    while True:
        s+=t; n+=1; t=t*y/n
        if abs(t)*2 < EPS/(1<<(m+2)) and n>3: break
    R=2*abs(t)    # |remainder| <= 2|y|^n/n! for |y|<=1/16
    r=I(s-R,s+R)
    for _ in range(m): r=r.sq()
    return r
def exp(X):
    X=I.c(X); return I(_exp_pt(X.lo).lo,_exp_pt(X.hi).hi)
# ---------- log ----------
def _atanh_pt(z):   # 0<=z<=1/3
    z=F(z); z2=z*z; s=F(0); t=z; k=0
    while True:
        s+=t/(2*k+1); k+=1; t*=z2
        if t < EPS: break
    R=t/((2*k+1)*(1-z2))
    return I(s,s+R)
_LN2=None
def ln2():
    global _LN2
    if _LN2 is None: _LN2=2*_atanh_pt(F(1,3))
    return _LN2
def _log_pt(x):
    x=F(x); assert x>0
    E=x.numerator.bit_length()-x.denominator.bit_length()
    m=x/(F(2)**E)
    while m>=2: m/=2; E+=1
    while m<1: m*=2; E-=1
    return E*ln2()+2*_atanh_pt((m-1)/(m+1))
def log(X):
    X=I.c(X); assert X.lo>0; return I(_log_pt(X.lo).lo,_log_pt(X.hi).hi)
# ---------- sqrt ----------
def _sqrt_dn(x):
    x=F(x); assert x>=0
    v=math.isqrt(math.floor(x*SC*SC)); return F(v,SC)
def sqrt(X):
    X=I.c(X); lo=_sqrt_dn(X.lo); hi=_sqrt_dn(X.hi)+F(1,SC)
    assert lo*lo<=X.lo and hi*hi>=X.hi
    return I(lo,hi)
# ---------- pi ----------
def _atan_inv(n):   # atan(1/n), alternating series
    x=F(1,n); x2=x*x; s=F(0); t=x; k=0; sg=1
    while True:
        s+=sg*t/(2*k+1); k+=1; t*=x2; sg=-sg
        if t/(2*k+1) < EPS: break
    R=t/(2*k+1)
    return I(s-R,s+R)
_PI=None
def pi():
    global _PI
    if _PI is None: _PI=16*_atan_inv(5)-4*_atan_inv(239)
    return _PI
# ---------- normal pdf / cdf ----------
def phi(X):
    X=I.c(X); return exp(-X.sq()/2)/sqrt(2*pi())
def _Phi_pt(x):
    x=F(x); x2=x*x; s=F(0); t=x; n=0
    while True:
        s+=t; ratio=x2/(2*n+3); t=t*ratio; n+=1
        if ratio<=F(1,2) and abs(t)<EPS: break
    R=2*abs(t)   # tail <= |t|/(1-ratio) with ratio<=1/2 (ratios decrease)
    S=I(s-R,s+R)
    return F(1,2)+phi(x)*S
def Phi(X):
    X=I.c(X); return I(_Phi_pt(X.lo).lo,_Phi_pt(X.hi).hi)
# ---------- bivariate normal CDF by the tetrachoric series ----------
KCR=F(10865,10000)   # Cramer: |He_n(x)| e^{-x^2/4} <= K sqrt(n!), K=1.086435 < 1.0865 (A&S 22.14.17)
def _Phi2_pt(h,k,r):
    """exact rational partial sum of the tetrachoric series at rational (h,k,r), |r|<=1/2, + tail."""
    h=F(h); k=F(k); r=F(r); ra=abs(r); assert ra<=F(1,2)
    a0,a1=F(1),h; b0,b1=F(1),k        # He_{n-1}, He_n
    s=F(0); c=F(1); N=0
    while True:
        N+=1; c=c*r/N                  # r^N/N!
        s+=c*a0*b0                     # He_{N-1}(h)He_{N-1}(k)
        a0,a1=a1,h*a1-N*a0; b0,b1=b1,k*b1-N*b0
        if ra**(N+1)/(N+1) < EPS: break
        if N%8==0:                      # keep sizes moderate: round s outward is not needed (exact); limit growth
            pass
    T=KCR*KCR*ra**(N+1)/((N+1)*(1-ra))   # >= phi(h)phi(k)*|tail| since e^{-(h^2+k^2)/4}/(2pi)<1
    return Phi(h)*Phi(k)+phi(h)*phi(k)*I(s)+I(-T,T)
def Phi2(h,k,r):
    """P(X<=h,Y<=k): increasing in h, k and r (dPhi2/dr = bivariate density > 0), so endpoint evaluation encloses."""
    h=I.c(h); k=I.c(k); r=I.c(r)
    return I(_Phi2_pt(h.lo,k.lo,r.lo).lo,_Phi2_pt(h.hi,k.hi,r.hi).hi)
def dPhi2(h,k,r):
    """(d/dh, d/dk) Phi2."""
    sq=sqrt(1-r.sq())
    return phi(h)*Phi((k-r*h)/sq), phi(k)*Phi((h-r*k)/sq)
