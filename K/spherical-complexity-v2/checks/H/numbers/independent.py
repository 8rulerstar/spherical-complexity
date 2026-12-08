"""Floating independent scalar search. Direct semicircle integrals and Gaussian tilt."""
import math
import csv
from functools import lru_cache
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

ROOT=Path(__file__).resolve().parent
PI=math.pi

def integral(f, splits=()):
    def density(t):
        return 2/PI*math.sin(t)**2*f(t)
    return quad(density,0,PI,points=splits,epsabs=7e-13,epsrel=7e-13,limit=320)[0]

@lru_cache(None)
def logdet(x):
    # The square-root edge parametrization leaves only a logarithmic singularity.
    if -2<x<2:
        t0=math.acos(x/2)
        return integral(lambda t:math.log(4*abs(math.sin((t+t0)/2)*math.sin((t-t0)/2))),[t0])
    if x>=2:
        return integral(lambda t:math.log(x-2+4*math.sin(t/2)**2))
    return logdet(-x)

@lru_cache(None)
def quadratic_cost(allowed,s):
    if allowed<=0:
        return 1e10
    def tilted_mean(z):
        return integral(lambda t:s/(4*math.sin(t/2)**2+2*s*z))
    if tilted_mean(0)<=allowed:
        return 0.
    z=brentq(lambda b:tilted_mean(b)-allowed,0,max(1.,1/allowed),xtol=1e-15)
    return integral(lambda t:.5*math.log1p(2*z*s/(4*math.sin(t/2)**2)))-z*allowed

def evaluate(E,p,c,gate,maximum=False):
    r=math.sqrt(c/2)
    a_grad=2*c+p*(1-c)
    curvature=2*c+p*(p-1)*(1-c)
    s=p*(1-c)/a_grad
    def value(b):
        a=(E-b)/r
        x=(2*r*a+p*b)/math.sqrt(curvature)
        base=.5*(1+math.log(curvature/a_grad))+logdet(x)-a*a/4-b*b/(2*(1-c))
        return base-(quadratic_cost(2-a,s) if gate else 0)
    # Search the p-body value; subtract the radial derivative barrier only in the maxima class.
    lo=max(E-1.999*r if gate else E-6*r,(2*math.sqrt(curvature)-2*E)/(p-2) if maximum else -12)
    hi=E+6*r
    fit=minimize_scalar(lambda b:-value(b),bounds=(lo,hi),method='bounded',options={'xatol':1e-14})
    return max(value(lo),-fit.fun)

def main():
    with (ROOT/'certified-points.csv').open() as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        E=float(row['depth']); maximum=row['class']=='maximum'
        for gate,col in [(False,'annealed_exponent'),(True,'spectral_upper_exponent')]:
            avg=float(row[col].split()[0].strip('['))
            ours=evaluate(E,6,.7,gate,maximum)
            assert abs(ours-avg)<7e-11,(row,gate,ours-avg)
            print(E,row['class'],col,format(ours,'.15f'),'difference',format(ours-avg,'.3g'))
    for gate,bmk in [(False,1.68966396791551049),(True,1.687287373730894309)]:
        E=brentq(lambda d:evaluate(d,6,.7,gate),1.68,1.70,xtol=1e-13)
        assert abs(E-bmk)<2e-10
        print('gate',gate,'zero',format(E,'.15f'))
    assert abs(logdet(0)+.5)<1e-11
    assert abs(quadratic_cost(.4,.6)-quadratic_cost(.4,.5))>.004
if __name__=='__main__':main()
