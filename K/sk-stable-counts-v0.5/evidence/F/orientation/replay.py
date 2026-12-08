"""Check |Y| bin probabilities by integrating over the tagged field, then normal noise."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root
from scipy.special import ndtr

here=Path(__file__).resolve().parent
inv_sqrt_two_pi=1/math.sqrt(2*math.pi)
def phi(x):
    return inv_sqrt_two_pi*math.exp(-x*x/2)

def run(e):
    m=2*e; d=2-m
    def system(parameters):
        t,u=parameters
        a=1+u*u/(d*(1+u))
        w=phi(t)/ndtr(t)
        return ((t+w)/math.sqrt(a)-m,(1-w*(t+w))/a-d*(1+u))
    result=root(system,[1.2,.1],tol=1e-12)
    assert np.max(np.abs(system(result.x)))<6e-15
    t,u=result.x
    a=1+u*u/(d*(1+u));v=d*(1+u);p=u/(u+d)
    noise=math.sqrt(1-p*(1+d*d/v))
    def interval(lo,hi):
        # For z>=-t, H=(t+z)/sqrt(a), and the remaining coordinate is Gaussian.
        def integrand(z):
            h=(t+z)/math.sqrt(a)
            shift=math.sqrt(p)*(1+d*(h-m)/v)
            mass=ndtr((hi-shift)/noise)-ndtr((lo-shift)/noise)
            mass+=ndtr((-lo-shift)/noise)-ndtr((-hi-shift)/noise)
            return phi(z)*mass/ndtr(t)
        return quad(integrand,-t,np.inf,epsabs=1e-14,epsrel=1e-13,limit=180)[0]
    edges=[i/4 for i in range(17)]+[np.inf]
    law=[interval(l,r) for l,r in zip(edges,edges[1:])]
    gaussian=[2*(ndtr(-l)-ndtr(-r)) for l,r in zip(edges,edges[1:])]
    assert abs(sum(law)-1)<2e-14
    def divergence(p,q):
        pieces=[]
        for x,y in zip(p,q):
            ratio=(x-y)/y
            pieces.append(y*((1+ratio)*math.log1p(ratio)-ratio))
        return math.fsum(pieces)
    return divergence(law,gaussian),divergence(gaussian,law)
with (here/'costs.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==5
for row in rows:
    observed=run(float(row['e']))
    certified=[float(row[k].split()[0].lstrip('[')) for k in ('forward_17_bins','reverse_17_bins')]
    assert max(abs(x-y) for x,y in zip(observed,certified))<4e-15
    print(row['e'],*(f'{x:.17g}' for x in observed))
