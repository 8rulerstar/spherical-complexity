"""Independent floating profile for one upper spectral band at depth .75."""
from math import log,pi,sqrt,exp,sin
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.integrate import quad

import sys
depth=float(sys.argv[1]) if len(sys.argv)==2 else .75
m,d=2*depth,2*(1-depth)
def mean(t):
    return t+exp(-t*t/2)/sqrt(2*pi)/ndtr(t)
def shape(u):
    a=1+u*u/(1+u)/d
    t=brentq(lambda t:mean(t)-m*sqrt(a),0,3)
    return a,t,(1-mean(t)*(mean(t)-t))/a
u=brentq(lambda u:d*(1+u)-shape(u)[2],0,.6)
a,t,v0=shape(u)
p0=u/(u+d)
def characteristic(p,db,v,k):
    omega=k*np.sqrt(p)*db/v/sqrt(a)
    phase=k*np.sqrt(p)*(1-db*m/v)+omega*t
    cr=1-p*(1+db*db/v)
    return np.exp(-(k*k*cr+omega**2)/2)*np.real(np.exp(1j*phase)*ndtr(t+1j*omega)/ndtr(t))
def bennett(x,v):
    w=2*x/v
    return v*((1+w)*np.log1p(w)-w)/4

def brownian(b,k):
    beta=2*b**1.5/(3*pi)
    rr=np.linspace(.004,.016,25)
    from scipy.optimize import minimize_scalar
    def bound(tt):
        gamma=-.5*tt*k*k*np.exp(-k*k/2)
        var=1/(1-2*gamma)
        mu=exp(-k*k*var/2)
        qvar=(1+exp(-2*k*k*var))/2-mu*mu
        L=-gamma-.5*np.log(1-2*gamma)-tt*mu+qvar*np.expm1(2*tt)/4-qvar*tt/2
        return L
    return min(k*(k+1)/2*(1.001*x)**2+exp(-k*k/2)+
       minimize_scalar(lambda tt:(bound(tt)+beta*np.log(1+2/x))/tt,
                       bounds=(.0001,.2),method='bounded').fun for x in rr)
def replay(b,k):
    p=np.linspace(.03,.75,600); vv=np.linspace(v0-.025,v0+.025,101)[:,None]
    r=m-vv/d; pv=1-d/(1-r); A=d/(1-r)**2
    reg= d/( (1-r)**2+r*b)*sqrt(4-b)*sqrt(b)/pi
    varF=2*A**2/(pi*sqrt(b))
    z=np.maximum(pv+reg-p,0)
    spectral=np.zeros(z.shape)
    for rho in np.linspace(.05,.97,45):
        th=rho*b/A
        spec=.5*(th*z-th*th*varF*(-rho-np.log(1-rho))/rho**2)
        spectral=np.maximum(spectral,spec)
    common=brownian(b,k)
    vals=[characteristic(p,db,vv,k) for db in (d,d-b)]
    mismatch=np.maximum(0,exp(-k*k/2)-np.maximum(*vals)-common)
    secs=[characteristic(p,db,vv,2*k) for db in (d,d-b)]
    vari=(1+np.maximum(*secs))/2
    row=bennett(mismatch,vari)
    dis=vv/d-1
    f=lambda x:(np.log1p(x)-x+x*x/2)/2
    vc=f(dis)-f(u)-(dis-u)*u*u/(2*(1+u))
    tot=vc+spectral+row
    idx=np.unravel_index(np.argmin(tot),tot.shape)
    return (tot[idx],b,k,float(vv[idx[0],0]),p[idx[1]],common)
if __name__=='__main__':
    for b in (.0005,.001,.0015,.002,.0025,.003,.004,.005,.0075,.01):
        print(max(replay(b,k) for k in (1.7,2.,2.25,2.5,2.75,3.,3.5,4.)))
