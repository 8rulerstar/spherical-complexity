"""Two direct Gaussian density-ratio checks and the finite-size chord correction."""
from fractions import Fraction as F
import numpy as np

for n,k in [(40,12),(80,57)]:
    cov=(np.eye(k)*(k-2)+np.ones((k,k)))/n
    v=np.linspace(-1,2,k);c=.027
    direct=-.5*((v+c)@np.linalg.solve(cov,v+c)-v@np.linalg.solve(cov,v))
    exact=-c*n*np.sum(v)/(2*(k-1))-n*c*c*k/(4*(k-1))
    assert abs(direct-exact)<1.e-11
    wrong=-c*n*np.sum(v)/(2*k)-n*c*c/4
    assert abs(direct-wrong)>1.e-8
    print('density ratio',n,k,direct,exact,'mutated denominator rejected',wrong)
n=80;k=57
B=sum(F(1,4*(m-1)) for m in (k,n-k))
theta=F(2,5);c=F(27,1000)
# A fixed point of integration in the RN identity leaves precisely this curvature.
middle=-B*(theta*c)**2
chord=-theta*B*c*c
assert middle>chord and middle==chord+B*theta*(1-theta)*c*c
print('zero finite-size correction rejected; exact excess',middle-chord)
