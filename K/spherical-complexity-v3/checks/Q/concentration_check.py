"""Exact hard-count jumps and independently contracted soft Lipschitz constants."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product


def window_roots(n, e, h, t):
    lo, hi = e-h, e+h
    return sum(comb(n, k)*2**k for k in range(1, n+1)
               if lo < e+h+t+F(1,k)-F(1,n) < hi)


def jet_along_great_circle(p):
    # At u=e1, tangent e2 the second derivative of the tensor feature has
    # one longitudinal (-p) component and two transverse factors for each slot pair.
    grad = hess = 0
    for entry in product(range(2),repeat=p):
        k=sum(entry)
        grad+=int(k==1)
        hess+=(-p if k==0 else 2 if k==2 else 0)**2
    return grad, hess


def main():
    e, h = F(8,5),F(1,100)
    for n in (3,8,32,101):
        t=min(h,F(1,2*n*(n-1)))
        assert window_roots(n,e,h,t)==0
        assert window_roots(n,e,h,-t)==2**n
        assert 1+window_roots(n,e,h,-t)>2**n*(1+window_roots(n,e,h,t))
        print(f'N={n} sharpened sub-log(2) jump fails: 0 versus {2**n} roots.')
    a=b=0
    for p,c in [(2,F(7,10)),(6,F(3,10))]:
        g,hess=jet_along_great_circle(p)
        a+=c*g
        b+=c*hess
        assert hess==p*p+4*comb(p,2)
    assert a==F(16,5) and b==F(172,5)
    assert b>3*F(52,5)  # dropping the radial/geodesic term fails
    print('Direct coefficient contractions: gradient variance*N',a,'Hessian directional variance*N',b)

if __name__=='__main__':
    main()
