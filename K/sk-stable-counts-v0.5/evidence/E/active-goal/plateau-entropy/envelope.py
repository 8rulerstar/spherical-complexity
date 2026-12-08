"""Outward integral of the binary entropy tangent bound in physical temperature units."""
from math import sqrt, log, log1p,exp
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import quad
from flint import arb as A,ctx
ctx.prec=140
here=Path(__file__).resolve().parent

def binary(a):
    z=sqrt(1-a);p=a/(2*(1+z))
    g=-p*log(p)-(1-p)*log1p(-p)
    grad=(log1p(z)-.5*log(a))/(2*z) if z>1e-7 else .5*(1+z*z/3)
    return g,grad
def binary_arb(a):
    z=(1-a).sqrt();p=a/(2*(1+z))
    return -p*p.log()-(1-p)*(-p).log1p(),((1+z).log()-a.log()/2)/(2*z)
def saddle(t):
    return brentq(lambda l:binary(exp(l))[1]-.5*t*t*exp(l),-4*log(t+2)-20,-1e-12,xtol=5e-14)
def entropy(t):
    x=exp(saddle(t))
    return binary(x)[0]-t*t*x*x/4
def floating(beta,t):
    # x=beta/b maps the pressure-integral tail to a bounded interval.
    return beta*t + quad(lambda x:entropy(beta/x),0,1,epsabs=1e-18,epsrel=3e-10)[0]
def directed(t,beta,factor,N):
    beta=A(beta);t=A(t);h=A(factor)
    lo=beta;lo_total=beta*t;hi_total=lo_total
    for j in range(N+1):
        last=j==N
        hi=lo*h
        target=float((lo*hi).sqrt().mid())
        x=A(format(exp(saddle(target)),'.16g'))
        g,grad=binary_arb(x)
        const=g-x*grad;squared=grad**2
        slope1=1/lo if last else 1/lo-1/hi
        slope3=1/lo**3 if last else 1/lo**3-1/hi**3
        hi_total+=beta*(const*slope1+squared*slope3/3)
        # Evaluate the very same relaxed envelope below by one constant feasible x.
        if not last:
            lo_total+=beta*(g*slope1-x*x*(hi-lo)/4)
        lo=hi
    return lo_total,hi_total
def main():
    rows=[]
    for s in ('1e-3','1e-4','1e-5','1e-6','1e-8','1e-10','1e-12'):
        t=float(s)
        sol=minimize_scalar(lambda l:floating(exp(l),t),bounds=(1,max(3,-.5*log(t))),method='bounded',options={'xatol':1e-9})
        b=format(exp(sol.x),'.12g'); f=floating(float(b),t)
        lo,hi=directed(s,b,'1.04',290)
        c,d=directed(s,b,'1.025',420)
        assert lo<d and c<hi and float(c.lower())<f<float(d.upper()) and d<1.0003*A(str(f))
        rows.append([s,b,str(c),str(d),f])
        print(s,b, 'relaxed thermal upper',d,'direct scalar integral',f)
        if s=='1e-6':
            k=10**9
            good=int(float(d.upper())*k)+1
            bad=int(float(c.lower())*k)
            assert d<A(good)/k and c>A(bad)/k
            print('same integral comparison',good/k,'accepted,',bad/k,'rejected')
    with (here/'relative-depth.csv').open('w',newline='') as st:
        w=csv.writer(st);w.writerow(('P_minus_e','beta_trial','envelope_objective_lower','quenched_upper','independent_scalar_integral'));w.writerows(rows)
if __name__=='__main__':main()
