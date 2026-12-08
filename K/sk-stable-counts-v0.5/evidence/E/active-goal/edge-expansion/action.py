"""Verify the local cost identity symbolically and by an independent resolvent calculation."""
from fractions import Fraction
from math import log1p
from scipy.linalg import solve_banded
import numpy as np
from itertools import product

def symbolic():
    # The polynomial identity has degree at most three in each variable.
    # Four distinct rational nodes along each axis determine it exactly.
    for s,t,a in product(map(Fraction,['1/9','1/7','1/5','1/3']),repeat=3):
        b=(1+t)*(1-a-s)
        B=(1+s)*(1-a-s)
        left=a*a+2*(b-1)+t*t-2*t-s*s+2*s
        right=(t-a-s)**2+2*(B-1)
        assert left==right and b*(1+s)==B*(1+t)
    s,t,a=map(Fraction,('1/4','1/7','-1/12'))
    assert (t-a-s)**2!=(t+a-s)**2

def f(s):
    return (log1p(s)-s+s*s/2)/2
def check(s,count):
    S=Fraction(s)
    r=[S/(1+j*S) for j in range(count)]
    diagonal=np.array([float(r[i+1]-r[i]) for i in range(count-1)]+[-float(r[-1])])
    squared=np.array([float(1-r[i+1]**2) for i in range(count-1)])
    tri=np.zeros((3,count));tri[1]=2-diagonal
    tri[0,1:]=-np.sqrt(squared);tri[2,:-1]=-np.sqrt(squared)
    tri[1,-1]-=1
    rhs=np.zeros(count);rhs[0]=1
    g=solve_banded((1,1),tri,rhs)[0]
    rate=sum(diagonal**2)/4+sum((squared-1)-np.log1p(squared-1))/2
    target=f(float(S))-f(float(r[-1]))+float(r[-1]**2)/4
    assert abs(1/g-1-float(S))<1e-11 and abs(rate-target)<1e-13
    return float(rate)
if __name__=='__main__':
    symbolic()
    for s in ['1/50','1/8','1/3']:
        costs=[check(s,n) for n in (2,8,32,128,512)]
        assert all(x>y for x,y in zip(costs,costs[1:])) and costs[-1]>f(float(Fraction(s)))
        print('r1',s,'limiting cost',f(float(Fraction(s))),'finite-depth costs',costs)
    print('opposite sign in local square fails at rational trial')
