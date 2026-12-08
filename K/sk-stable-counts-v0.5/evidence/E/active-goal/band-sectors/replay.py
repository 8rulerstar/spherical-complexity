"""Independent real-variable quadratures for the uniform band test at three depths."""
from math import cos, exp, log1p, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
import numpy as np

band = .005
rho_remainder = quad(lambda x: (-log1p(-x)-x)/x**2.5, 0, 1, epsabs=2e-11)[0]


def make(e):
    m, d = 2*e, 2-2*e

    def normal(u):
        prec = 1+u*u/((1+u)*d)
        def mass(beta):
            density = lambda h: exp(-prec*h*h/2+beta*h)
            mean_eq = quad(lambda h:(h-m)*density(h), 0, 12, epsabs=1e-13)[0]
            return density, mean_eq
        linear = brentq(lambda c: mass(c)[1], 0, 3)
        density = mass(linear)[0]
        total = quad(density,0,12)[0]
        var = quad(lambda h:(h-m)**2*density(h),0,12)[0]/total
        return var, lambda h:density(h)/total

    us = brentq(lambda u:normal(u)[0]-d*(1+u), 0, .65)
    vs,density = normal(us)
    node, weight = np.polynomial.legendre.leggauss(80)
    x = 6*(1+node)
    w = 6*weight*np.array([density(h) for h in x])
    assert abs(sum(w)-1)<3e-13

    def losses(coords):
        v,p,h = coords
        r = m - v/d
        cap = d/(1-r)**2
        atom = 1-d/(1-r)
        regular = d*sqrt(band*(4-band))/(((1-r)**2+r*band)*pi)
        theta = band/cap
        gs = max(0,(theta*(atom+regular-p)+theta**2*(1-p)**2/2
                    -band**1.5*rho_remainder/pi)/2)
        vloss = (1-(min(v,vs)/d)**-2)*((v-vs)/d)**2/4
        residual = 1-p*(1+h*h/v)
        if residual<0: return float('inf')
        expected = exp(-2*residual)*np.dot(w,np.cos(2*sqrt(p)*(1+h*(x-m)/v)))
        return vloss+gs+max(0,.11867-expected)**2/2
    return losses


if __name__=='__main__':
    for e in [.755,.7565,.758]:
        f = make(e)
        d = 2-2*e
        res = minimize(f,[.65,.37,d],bounds=[(.62,.705),(.15,.58),(d-band,d)],
                       method='Nelder-Mead',options={'xatol':1e-11,'fatol':1e-14})
        print(e, 'sampled minimum', res.fun, 'at', res.x, flush=True)
        assert res.success and res.fun>.00018
        if e==.755:
            control = f([.653,.335,.49])
            assert .00018 < control < .0005
            print('same three tests at shifted threshold witness',control)
