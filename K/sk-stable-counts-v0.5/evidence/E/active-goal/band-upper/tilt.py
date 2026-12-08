"""Gaussian shell and spectral dual choices for the band calculation."""
from math import log,pi,sqrt,exp
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize, minimize_scalar
from refined import m,d,u,a,t,v0,p0,brownian


def row(v,p,db,k,cut,tau,gam,bet):
    sr=np.sqrt(p)
    base=sr*(1-db*m/v)
    slope=sr*db/v
    cc=np.maximum(0.,1-p*(1+db*db/v))
    mu=base+slope*t/sqrt(a)
    vv=cc+slope*slope/a
    cov=slope/a
    den=1-2*gam*vv
    lin=bet+2*gam*mu
    my=mu+vv*lin/den
    mh=t/sqrt(a)+cov*lin/den
    vh=1/a+2*gam*cov**2/den
    shape=mh/np.sqrt(vh)
    lognorm=-gam+bet*(mu-sr)+gam*mu**2-np.log(den)/2+vv*lin**2/(2*den)+np.log(ndtr(shape)/ndtr(t))
    def cf(omega):
        return np.real(np.exp(1j*omega*my-.5*omega**2*vv/den)*ndtr(shape+1j*omega*cov/den/np.sqrt(vh))/ndtr(shape))
    cos=cf(k);var=(1+cf(2*k))/2-cos*cos
    return tau*(cut-cos)-lognorm-var*(np.expm1(2*tau)-2*tau)/4


def geom(b,k):
    beta=2*b**1.5/(3*pi)
    def obj(z):
        r,tt,gam=z
        if not 0<r<.1 or not 0<tt<1 or gam>=.45:return 100
        std=1/(1-2*gam)
        mu=exp(-k*k*std/2);var=(1+exp(-2*k*k*std))/2-mu*mu
        kk=-gam-log(1-2*gam)/2-tt*mu+var*(np.expm1(2*tt)-2*tt)/4
        cut=-(kk+beta*log(1+2/r))/tt-k*(k+1)*(1.001*r)**2/2
        return -cut
    opt=minimize(obj,[.014,.06,-.02],method='Nelder-Mead',options={'maxiter':800,'xatol':1e-10,'fatol':1e-12})
    return -opt.fun,opt.x


def opt(b,k,v,p):
    cutoff,args=geom(b,k)
    fun=lambda x:-row(v,p,d-b/2,k,cutoff,*x)
    sol=minimize(fun,[.03,-.003,.009],method='Nelder-Mead',options={'maxiter':800,'xatol':1e-9,'fatol':1e-13})
    return -sol.fun,sol.x,args,cutoff

if __name__=='__main__':
    for b in (.003,.004,.005,.006):
        for p in (.29,.33,.37):
            print(b,p,opt(b,2.,.656,p))
