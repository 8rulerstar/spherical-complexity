"""Direct half-line quadrature of row moments and angular quadrature at the edge."""
import csv
from math import exp, log, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre


ENERGIES = ("0.6722", "0.673", "0.675", "0.68", "0.69", "0.70", "0.72", "0.74", "0.75", "0.76", "0.763")


def row(a, p):
    def moment(k):
        return quad(lambda h: h**k*exp(-a*h*h/2+p*h), 0, float("inf"),
                    epsabs=1e-12, epsrel=1e-12)[0]
    mass = moment(0)
    mean = moment(1)/mass
    return mass, mean, moment(2)/mass-mean**2


def fixed_mean(a, m):
    return brentq(lambda p: row(a,p)[1]-m, -.5, 5., xtol=2e-14)


def angular(u):
    # Integrate the logarithm before evaluating the chi-square Chernoff cost.
    # y comes from the unnormalized one-direction tilt at the saddle.
    y = u*u/(1-u)
    def integrand(theta):
        from math import log1p
        denom = 4*sin(theta/2)**2
        return 2/pi*sin(theta)**2*log1p(y/denom)
    edge = quad(integrand, 0, pi, points=[max(1e-10,sqrt(y))],
                epsabs=2e-17, epsrel=8e-14, limit=200)[0]
    from math import log1p
    return (edge-log1p(y/(1+u)))/2


def optimize(e):
    m = 2*e
    k = 2-m
    def saddle(u):
        a=1+u*u/((1+u)*k)
        p=fixed_mean(a,m)
        return a,p,row(a,p)
    def equation(u):
        a,p,(_,_,v)=saddle(u)
        return v-k*(1+u)
    u=brentq(equation, 0., .999, xtol=5e-15)
    a,p,(mass,_,v)=saddle(u)
    cost=angular(u)
    # Reference density of the GOE rows integrated in raw Lebesgue coordinates.
    upper=log(2*mass/sqrt(2*pi))+m*m/4-p*m-(1-a)*(m*m+v)/2-cost
    return u,p,upper


def main():
    from math import isclose
    with open(Path(__file__).with_name('replay.csv'), 'w') as out:
        writer=csv.writer(out)
        writer.writerow(("energy","u","linear","upper"))
        for e in ENERGIES:
            u,p,upper=optimize(float(e))
            writer.writerow((e,format(u,'.14f'),format(p,'.14f'),format(upper,'.15f')))
            print(e,format(u,'.14f'),format(p,'.14f'),format(upper,'.15f'))
        assert .095<optimize(.70)[2]<.101
        assert not isclose(angular(.3),(.3**2/4-.3/2+log(1.3)/2)*1.05,rel_tol=.002)
if __name__=='__main__':
    main()
