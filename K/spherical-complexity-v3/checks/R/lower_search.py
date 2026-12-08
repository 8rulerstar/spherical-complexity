"""Propose rational witness parameters for the unrestricted direction barrier."""
import math
from scipy.optimize import brentq, differential_evolution
from functools import lru_cache
import numpy as np
g=math.sqrt(.35); b=.3; B=10.4; h=4*g; s=9/16
def score(E,a):
    r=6*E-h*a
    omega_prime=(r-math.sqrt(max(0,r*r-4*B)))/(2*B)
    d=(a-(2-s))/s
    return -h*omega_prime-a/2+g*(E-g*a)/b-d*d/(2*s*(1-d))
def band_series(z):
    # Sum z^n/(n(n-3/2)) using its elementary integral.
    return (2/3)*(2*z**1.5*math.atanh(math.sqrt(z))+math.log1p(-z)+z)
@lru_cache(maxsize=16)
def known(E):
    return brentq(lambda a:score(E,a),2-s,1.99)
def data(E,eps,l,z,q,part=None):
    a0=known(E); spread=math.sqrt(2*eps/(.5+g*g/b-h*h/(2*B)))
    if part is None:
        a=a0-spread; A=a0+spread
    else:
        lpart,rpart=part
        a=a0+spread*lpart; A=a0+spread*rpart
        eps*=1-max(0,lpart,-rpart)**2
    d=2-a; k=7*d/9; al=1-d/(1-k); q0=(1-k)**2/d
    dmin=2-A; kmin=7*dmin/9; q1=(1-kmin)**2/dmin
    lam=z*l*q0
    m0=math.sqrt(l)*math.sqrt(4-l)/(math.pi*(q1+(7/9)*l))
    mass=al+m0-2*eps/lam-l**1.5*band_series(z)/(math.pi*lam)
    if mass<=q or q<=0: return -1,mass
    R=E+g*a-4*g; lin=R**2*q**6/b
    t=math.sqrt(1-q*q)
    ee=(E-g*a)/math.sqrt(b)
    Y=2*g*(2-a)*q/(t*math.sqrt(6*b))
    Ymin=2*g*(2-A-l)*q/(t*math.sqrt(6*b))
    eemin=(E-g*A)/math.sqrt(b)
    a12=math.sqrt(6)*q**5*t; a22=5*q**4*t*t-q**6
    n2=max(abs(q**6*ee-a12*Ymin),abs(q**6*eemin-a12*Y))**2+max(abs(a12*ee-a22*Ymin),abs(a12*eemin-a22*Y))**2+q**10*4*g*g*(4-a*a)/(6*b)
    op=q**6+2*a12+5*q**4+q**5
    net=lin-n2/(1-op)+l**1.5/(3*math.pi)*math.log1p(-(q/mass)**2)
    return net,mass
if __name__=='__main__':
    for E,eps in [(1.60,6e-8),(1.63,1.5e-6),(1.66,1.25e-5)]:
        for scale in [1,2,3,4]:
            ee=eps*scale
            def obj(w):
                l,z,q=math.exp(w[0]),w[1],w[2]
                return -data(E,ee,l,z,q)[0]*1e9
            best=differential_evolution(obj, [(-15,-4),(.3,.9999),(.02,.24)],seed=12,popsize=20,tol=1e-8)
            print(E,ee,known(E),math.exp(best.x[0]),*best.x[1:],-best.fun/1e9,flush=True)
