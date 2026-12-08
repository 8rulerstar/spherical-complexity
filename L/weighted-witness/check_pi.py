"""Rational certificate for the two binary64 pi endpoints used by witness.cpp."""
from fractions import Fraction as F
def arctan(n):
    x=F(1,n)
    partial=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(25))
    return partial-x**51/51,partial
a,b=arctan(5)
c,d=arctan(239)
assert F(3.1415926535897927)<16*a-4*d<=16*b-4*c<F(3.141592653589794)
print('Machin enclosure inside both binary64 pi endpoints.')
