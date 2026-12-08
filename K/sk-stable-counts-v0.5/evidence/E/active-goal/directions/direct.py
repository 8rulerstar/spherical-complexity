"""Independent scalar quadrature of row density, angular density, and coordinate test."""
from pathlib import Path
from math import exp, sqrt, pi, cos
import csv
from scipy.integrate import quad
from scipy.optimize import root
from scipy.special import ndtr

here=Path(__file__).resolve().parent
def solve(e):
    m=2*e;d=2-m
    # Integrate the tilted Gaussian density directly, then match the two moments.
    def stats(u,linear):
        a=1+u*u/((1+u)*d)
        density=lambda x: exp(linear*x-a*x*x/2)
        vals=[quad(lambda x: x**order*density(x),0,35,epsabs=1.e-12,epsrel=1.e-12)[0] for order in range(3)]
        return vals[1]/vals[0], vals[2]/vals[0], density,vals[0]
    def equations(x):
        u,linear=x
        m1,m2,_,_=stats(u,linear)
        return m1-m,m2-m*m-d*(1+u)
    ans=root(equations,[.2,1.3],tol=1.e-12)
    assert max(map(abs,equations(ans.x)))<2e-13
    u,linear=ans.x
    v=d*(1+u);m1,m2,density,norm=stats(u,linear)
    r=m-v/d
    # x=2 cos(theta) cancels the (2-x) edge singularity.
    def angular(theta):
        z=2*cos(theta)
        return d*(1+cos(theta))/(pi*(1+r*r-r*z))
    moments=[quad(lambda t:angular(t)*(2*cos(t))**j,0,pi,epsabs=1.e-13)[0] for j in range(3)]
    p=1-moments[0]
    assert abs(moments[1]+2*p-m)<2e-13 and abs(moments[2]+4*p-m*m-v)<2e-13
    residual=1-p*(1+d*d/v)
    expectation=quad(lambda x:density(x)*cos(2*sqrt(p)*(1+d*(x-m)/v)),0,35,epsabs=1.e-13)[0]/norm
    return v,p,exp(-2*residual)*expectation-exp(-2)
if __name__=='__main__':
    data=list(csv.DictReader((here/'coordinates.csv').open()))
    for row in data:
        e=float(row['energy'])
        v,p,delta=solve(e)
        def midpoint(col):
            return float(row[col].strip('[]').split()[0])
        assert abs(p-midpoint('mass_at_two'))<1e-12 and abs(v-midpoint('optimal_variance'))<1e-12 and abs(delta-midpoint('cosine_minus_normal'))<1e-12
        print(e,'v, atom via angular integration, cosine deviation',v,p,delta)
