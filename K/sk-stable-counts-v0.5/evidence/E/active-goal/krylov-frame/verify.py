"""Exact quadratic Taylor jets and rational-grid polynomial identity check."""
from fractions import Fraction as F


class Jet:
    def __init__(self, a=0, b=0, c=0):
        self.t=tuple(map(F,(a,b,c)))
    @staticmethod
    def convert(v):
        return v if isinstance(v,Jet) else Jet(v)
    def __add__(self,other):
        return Jet(*(x+y for x,y in zip(self.t,self.convert(other).t)))
    __radd__=__add__
    def __neg__(self):
        return Jet(*(-x for x in self.t))
    def __sub__(self,other):
        return self+(-self.convert(other))
    def __rsub__(self,other):
        return self.convert(other)-self
    def __mul__(self,other):
        other=self.convert(other).t
        return Jet(*(sum(self.t[j]*other[i-j] for j in range(i+1)) for i in range(3)))
    __rmul__=__mul__
    def inverse(self):
        a,b,c=self.t
        return Jet(1/a,-b/a**2,b*b/a**3-c/a**2)
    def __truediv__(self,other):
        return self*self.convert(other).inverse()
    def __rtruediv__(self,other):
        return self.convert(other)*self.inverse()


def sectors(v,s):
    m=2-v; z=s+1/s
    base=1/(z-m-v*s)
    vals=Jet()
    for sign in (-1,1):
        h=Jet(0,sign)
        alpha=m+v*h/(1+h)
        # Square the vector's portion outside its initial site directly.
        beta2=v*((1+v*h)/(1+h)-v*h*h/((1+h)*(1+h)))
        vals+=(1+h)/2/(z-alpha-beta2*s)
    assert vals.t[:2]==(base,0)
    return vals.t[2]/(v*base*base)


def check(f):
    for i in range(1,7):
        for j in range(1,7):
            v,s=F(i,8),F(j,9)
            if sectors(v,s)!=f(v,s): return False,(v,s)
    return True,None


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    # On clearing the denominators the two polynomial degrees are <=5.
    good,_=check(lambda v,s:v*v*s*s/(1-s))
    assert good
    bad,witness=check(lambda v,s:v*v*s*s/(1+s))
    assert not bad
    print('exact degree-bounded rational polynomial grid: 36 equalities PASS')
    print('altered sign of every odd coefficient FAIL at (v,s)=',*witness)
