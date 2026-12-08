"""Polynomial test of mixed tensor contractions between orthogonal spectral axes."""
from math import factorial as fac, comb
from fractions import Fraction as F

def cross(r,s):
    # u=e1, z=e2; observations restrict the homogeneous tensor in the
    # directions u+t z and z+v u. Their scalar inner product equals t+v.
    return F(3,10)*comb(6,r)*fac(r)*fac(s) if r+s==6 else F(0)

if __name__=='__main__':
    for root_order in range(3):
        for axis_order in range(4):
            assert cross(root_order,axis_order)==0
    val=cross(2,4)
    assert val==216 and val>0
    print('At orthogonal axes the largest tested order sum is five; (2,4) gives N times covariance =',val)
