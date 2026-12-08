"""Exact factorization of the determinant of the symmetric curvature form."""
from flint import fmpq_mpoly_ctx
P=fmpq_mpoly_ctx.get(['t','a','r','m'])
class Rat:
    def __init__(self,n,d=1):
        if isinstance(n,Rat):self.n,self.d=n.n,n.d;return
        if not hasattr(n,'terms'):n=P.constant(n)
        if not hasattr(d,'terms'):d=P.constant(d)
        g=n.gcd(d)
        self.n,self.d=n//g,d//g
    def __add__(self,o):
        o=Rat(o);return Rat(self.n*o.d+o.n*self.d,self.d*o.d)
    __radd__=__add__
    def __neg__(self):return Rat(-self.n,self.d)
    def __sub__(self,o):return self+-Rat(o)
    def __rsub__(self,o):return Rat(o)+-self
    def __mul__(self,o):
        o=Rat(o);return Rat(self.n*o.n,self.d*o.d)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=Rat(o);return Rat(self.n*o.d,self.d*o.n)
    def __rtruediv__(self,o):return Rat(o)/self
    def __pow__(self,k):return Rat(self.n**k,self.d**k)
    def __str__(self):return str(self.n)+' / '+str(self.d)
t,a,r,m=map(Rat,P.gens())
eta=(1-1/t)/2
lam=a*(1-4*eta)/2
F0=1/(1-4*eta);F1=(2-4*eta)*F0**2;F2=F0**3
G00=-r*r+2*eta*r*r
G11=r*r/2-1+2*(lam*m+eta*(m*m+r*r)-eta/(1-2*eta)-lam**2*F1+4*eta**2*r*r*F0)
G22=Rat(-1)/2+2*(eta*r*r+eta**2/(1-2*eta)**2+lam**2*F2)
G01=(m*r+2*(-2*lam*r-2*eta*m*r-4*lam*eta*r*F0))/2
G02=(r*r-4*eta*r*r)/2
G12=2*(lam*r+eta*m*r+2*lam*eta*r*F1)
for e in [G00,G11,G22,G01,G02,G12]:print(e)
det=G00*(G11*G22-G12**2)-G01*(G01*G22-G12*G02)+G02*(G01*G12-G02*G11)
print('det numerator factors',det.n.factor())
print('det denominator factors',det.d.factor())
edge=(r*r-(2-m)*(2-a-t))*((2+m)*(2+a-t)-r*r)
print('det divided by endpoint factors',det/edge)

assert (det-edge*t*r*r/(8*(2-t))).n.is_zero()
print('exact determinant polynomial identity verified')
