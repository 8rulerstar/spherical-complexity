"""Polynomial identities from the two-value, one-planar-gradient covariance, over Q."""
from fractions import Fraction as F


class Poly(tuple):
    def __new__(cls, *numbers):
        coeffs = [F(v) for v in numbers]
        while len(coeffs)>1 and not coeffs[-1]:
            coeffs.pop()
        return super().__new__(cls, coeffs)

    def __add__(self, other):
        other = poly(other)
        return Poly(*(a+b for a,b in zip(pad(self,other),pad(other,self))))

    __radd__ = __add__

    def __mul__(self, other):
        other = poly(other)
        c = [F(0)]*(len(self)+len(other)-1)
        for i,a in enumerate(self):
            for j,b in enumerate(other):
                c[i+j] += a*b
        return Poly(*c)

    __rmul__ = __mul__

    def __neg__(self):
        return Poly(*(-a for a in self))

    def __sub__(self, other):
        return self+-poly(other)

    def __rsub__(self, other):
        return poly(other)+-self


def pad(a,b):
    return tuple(a)+(0,)*max(0,len(b)-len(a))


def poly(a):
    return a if isinstance(a, Poly) else Poly(a)


def verify(cross=60):
    x = Poly(0,1)
    c,b = F(7,10),F(3,10)
    A=2*c+6*b
    h=2*c+6*b*x*x  # xi'(q)/q
    h2=2*c+30*b*x*x
    P=A+(1-x)*h2-x*h
    d1=c*(1+x)
    d2=b*(1+x*x*x)
    k1,k2=2*c,6*b*x*x
    f=(1-x)*x
    t11=P*d1-f*k1*k1
    t12=-f*k1*k2
    t22=P*d2-f*k2*k2
    det=t11*t22-t12*t12
    d=Poly(23,18,63,77,18,9)
    n11=F(90,7)*Poly(1,1,6,1,1)
    n12=Poly(0,0,-cross)
    n22=F(10,3)*Poly(0,0,23,18,9)
    # The matrix T=P*S. Check the scaled adjugate directly, coefficient by coefficient.
    if d*P*t12!=x*det*n12:
        return False
    assert d*(F(1,c)*det-P*t22)==x*det*n11
    assert d*(F(1,b)*det-P*t11)==x*det*n22
    v=F(1,256)*Poly(256,207,207,81,81)
    assert (1-x)*v==1-F(1,A*A)*x*h*h
    return True


if __name__ == "__main__":
    assert verify()
    assert not verify(59)
    print("Four rational polynomial identities passed; changing cross coefficient 60 to 59 was rejected.")
