"""Quadrature check of the fixed-band upper with no complex normal transforms."""
from math import exp, log, log1p, pi, sqrt
import numpy as np
import sys
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
from numpy.polynomial.legendre import leggauss

e=float(sys.argv[1]) if len(sys.argv)==2 else .75
assert e in (.74,.75)
d,m=2*(1-e),2*e
band,k,cut=(.003,2.,.1238) if e==.74 else (.005,2.,.11867)
def unnormalized(h,mean,prec):
    return np.exp(-.5*prec*(h-mean)**2)
def field(u):
    a=1+u*u/((1+u)*d)
    def signed(mu):
        return quad(lambda h:(h-m)*exp(-a*(h-mu)**2/2),0,np.inf)[0]
    center=brentq(signed,0.,2.)
    mass=quad(lambda h:exp(-a*(h-center)**2/2),0,np.inf)[0]
    var=quad(lambda h:(h-m)**2*exp(-a*(h-center)**2/2),0,np.inf)[0]/mass
    return a,center,mass,var
u=brentq(lambda u:field(u)[-1]-d*(1+u),0.,.6)
a,center,mass,vref=field(u)
x,ws=leggauss(84); x=(x+1)*6;ws*=6*unnormalized(x,center,a)/mass
assert abs(sum(ws)-1)<2e-12
def common():
    tau,gamma,rad=(.0316,-.00873,.0135) if e==.74 else (.045,-.0125,.0166)
    # Integrate against the original normal, leaving its radial multiplier inside.
    drift=quad(lambda z:exp(-z*z/2+gamma*(z*z-1))/sqrt(2*pi),-12,12)[0]
    mm=[quad(lambda z:exp(-z*z/2+gamma*(z*z-1))*np.cos(j*k*z)/sqrt(2*pi),-12,12)[0]/drift for j in (1,2)]
    cumulant=log(drift)-tau*mm[0]+((1+mm[1])/2-mm[0]**2)*(np.expm1(2*tau)-2*tau)/4
    beta=2*band**1.5/(3*pi)
    return cumulant+tau*(cut+k*(1+k)*(1.001*rad)**2/2)+beta*log1p(2/rad)
rhos=(.3,.5,.7,.8,.9,.95,.99,1.)
kernel=[quad(lambda z:(-log1p(-rho*z)-rho*z)/z**2.5,0,1,epsabs=5e-12)[0] for rho in rhos]
def spec(v,p):
    r=m-v/d
    A=d/(1-r)**2
    reg=d*sqrt(4-band)*sqrt(band)/(((1-r)**2+r*band)*pi)
    z=1-d/(1-r)+reg-p
    return max(0,*[(rho*band/A*z + (rho*band/A*(1-p))**2/2-band**1.5*J/pi)/2
                   for rho,J in zip(rhos,kernel)])
def rows(v,p,h):
    mu=sqrt(p)*(1+h*(x-m)/v)
    cv=max(0.,1-p*(1+h*h/v))
    losses=[0.]
    for tau in (.01,.02,.03,.05,.08):
        for ga,be in ((0.,0.),(.15*tau,.31*tau)):
            den=1-2*ga*cv
            lin=be+2*ga*mu
            avg=mu+cv*lin/den
            amp=ws*np.exp(-ga + be*(mu-sqrt(p))+ga*mu**2 + cv*lin**2/(2*den))/sqrt(den)
            total=amp.sum()
            def avgcos(j):
                return (amp@np.cos(k*j*avg))*exp(-.5*(k*j)**2*cv/den)/total
            m1,m2=avgcos(1),avgcos(2)
            losses.append(tau*(cut-m1)-log(total)-((1+m2)/2-m1*m1)*(np.expm1(2*tau)-2*tau)/4)
    return max(losses)
def evaluate(x):
    v,p,h=x
    if not .62<=v<=.705 or not 0<p<1 or not d-band<=h<=d or p*(1+h*h/v)>1:
        return 2.
    variance=(1-1/min(v/d,vref/d)**2)*((v-vref)/d)**2/4
    return variance+spec(v,p)+rows(v,p,h)
if __name__=='__main__':
    print('quadrature saddle u, v',u,vref,'common bad-event rate',common())
    assert common()<0
    if e==.75: assert abs(common()+.00000237677505614635)<2e-12
    # An independent boundary search. The global proof uses interval boxes.
    values=[]
    for h in (d-band,d-band/2,d):
        res=minimize(lambda x:evaluate((*x,h)),(.654,.327),method='Nelder-Mead',
                     options={'xatol':1e-12,'fatol':1e-14})
        assert res.success
        values.append(res.fun)
        print('band mean shift',h,'best sampled variance, mass',*res.x,'rate',res.fun)
    witness=evaluate((.6621,.29336,d) if e==.74 else (.6533,.3301,d))
    print('same mutated threshold evaluated at witness',witness)
    if e==.74: assert .00013<min(values)<=witness<.00017
    else: assert .00025<min(values)<=witness<.00029 and abs(witness-.000267426898119968)<5e-11
