"""Independent half-line and semicircle quadratures for the finite-band diagnosis."""
from itertools import product
from math import cos,exp,log,pi,sqrt
from scipy.integrate import quad
from scipy.optimize import brentq


def row(a,p):
    def mw(j):
        return quad(lambda h:h**j*exp(-a*h*h/2+p*h),0,20,epsabs=1e-13)[0]
    z=mw(0)
    return z,mw(1)/z,mw(2)/z-(mw(1)/z)**2


def fixed(u):
    a=1+u*u/(.5*(1+u))
    p=brentq(lambda p:row(a,p)[1]-1.5,1.,2.)
    return a,p,row(a,p)[2]


def spectral_mass(v,band):
    d=.5;r=1.5-v/d
    # x=2-b s² also removes the square-root singularity from 1/P.
    dens=lambda s:d*sqrt(band)*sqrt(4-band*s*s)/(pi*(1+r*r-r*(2-band*s*s)))
    mass=quad(dens,0,1)[0]
    displacement=quad(lambda s:dens(s)*band*s*s,0,1)[0]
    p=1-d/(1-r)+mass
    return p, .5-displacement/p


def main():
    u=brentq(lambda u:fixed(u)[2]-.5*(1+u),.2,.4)
    a,ell,v0=fixed(u)
    p0=u/(u+.5)
    c0=1-p0*(1+.25/v0)
    mass,db=spectral_mass(v0,1e-6)
    z=row(a,ell)[0]
    def characteristic(v,p,delta):
        c=1-p*(1+delta*delta/v)
        return exp(-2*c)*quad(lambda h:cos(2*sqrt(p)*(1+delta*(h-1.5)/v))*
                exp(ell*h-a*h*h/2)/z,0,20,epsabs=1e-13)[0]-exp(-2)
    print('endpoint',characteristic(v0,p0,.5),'finite band',mass,db,
          characteristic(v0,mass,db))
    assert -.034<characteristic(v0,mass,db)<-.033
    changed=[]
    for v in (v0-1e-5,v0+1e-5):
        p,delta=spectral_mass(v,1e-6)
        r=1.5-2*v
        for sign,bd in product((-1,1),(.5-1e-6,.5)):
            palt=p+sign*2*.5/(1-abs(r))**2/1e-6*1e-9
            changed.append(characteristic(v,palt,bd))
    print('corner signed statistics',min(changed),max(changed))
    assert max(changed)<-.032
    # Independent coarse bounds with expanded boxes.
    p_low,p_high=.38944,.39292
    v_low,v_high=.66046,.66049
    cmin=1-p_high*(1+.25/v_low)
    cmax=1-p_low*(1+(.5-1e-6)**2/v_high)
    coef0=sqrt(p0)*.5/v0
    area=2*max(abs(cmin-c0),abs(cmax-c0))
    area+=2*max(abs(sqrt(p_low)-sqrt(p0)),abs(sqrt(p_high)-sqrt(p0)))
    area+=2*sqrt(v_high)*max(abs(sqrt(p_low)*(.5-1e-6)/v_high-coef0),
                               abs(sqrt(p_high)*.5/v_low-coef0))
    assert area<.0107
    print('enlarged boxed error',area,'net exponent',2/(3*pi)*1e-9*log(4001))
if __name__=='__main__': main()
