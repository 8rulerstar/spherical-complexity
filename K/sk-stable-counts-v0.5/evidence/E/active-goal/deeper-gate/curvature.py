"""Tensor rational interpolation proof of the factored central coefficient."""
from fractions import Fraction as F
from itertools import product
def check(sign):
    for i,j,k in product(range(5),range(5),range(7)):
        m,v,a=F(i,3),F(j,4),F(k-2,5)
        K=1-v/2-a*m+a*a;H=(1-a*a)/2
        L=2*(-4*(K*H-a*a*v)+H*(m-2*a)**2+2*a*v*(m-2*a)+K*v)
        R=(v-(2-m)*(1+sign*a))*((2+m)*(1+a)-v)
        if L!=R:return i,j,k,L,R
    return None
assert check(-1) is None
witness=check(+1)
assert witness is not None
print('175 rational grid equalities; altered expression failed at',witness)
