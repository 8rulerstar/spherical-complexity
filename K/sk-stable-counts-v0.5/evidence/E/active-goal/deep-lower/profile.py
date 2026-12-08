"""Coupled row pairs with independently adjustable degree-three and degree-four moments."""
import numpy as np
from scipy.special import logsumexp, roots_legendre, roots_laguerre
from scipy.optimize import root
from functools import lru_cache
import sys


@lru_cache(None)
def grid(b, e, mode):
    if mode == 'leg':
        node, weight = roots_legendre(66)
        x=b+(1+node)*(8.5-b)/2
        w=np.log(weight*(8.5-b)/2)
    else:
        y, weight=roots_laguerre(120)
        x=b+.18*y
        w=np.log(.18*weight)+y
    m=2*e
    t=(x-m)/.7
    B=np.array([t,t*t,t**3,t**4])
    return x,w-.5*np.log(2*np.pi),B


def compute(e,b,c3,c4,qvals,mode='leg',sv=0):
    x,lw,B=grid(b,e,mode)
    m=2*e
    v=2-m-sv
    vunit=v/.49
    h0=lw-(x-e)**2/2+c3*B[2]+c4*B[3]
    def raw(t):
        h=h0+t@B[:2]
        z=logsumexp(h)
        p=np.exp(h-z)
        return z,p
    fit=root(lambda t: B[:2]@raw(t)[1]-[0,vunit],[.5,-.25])
    if abs(B[:2]@raw(fit.x)[1]-[0,vunit]).max()>1e-6:raise ValueError('one')
    lp,p=raw(fit.x);target=B@p
    params=np.r_[fit.x,c3,c4]
    J=np.log(2)-e*e/2+lp-params@target
    out=[]
    dx2=(x[:,None]-x)**2
    sx=x[:,None]+x
    xp=np.r_[e,e,params]
    for q in qvals:
        fr=np.array([(1+q)/2,(1-q)/2])
        blocks=[lw[:,None]+lw-.5*np.log(1-q*q)-dx2/(4*(1-r)) for r in (q,-q)]
        def fun(t,ret=False):
            f=t[2:]@B
            pot=f[:,None]+f
            ms=[];lp=[]
            for z,r,base in zip(t,(q,-q),blocks):
                h=base+pot-(sx-2*z)**2/(4*(1+r))
                zz=logsumexp(h)
                pa=np.exp(h-zz).sum(axis=0)
                ms.append(B@pa);lp.append(zz)
            residual=np.r_[m+.7*np.array(ms)[:,0]-2*t[:2],fr@np.array(ms)-target]
            if ret:
                R=np.log(2)-fr@np.log(fr)-t[:2]@t[:2]/2+fr@lp-2*t[2:]@target-2*J
                if t[-1]<0:
                    Hess=(2*t[-3]-3*t[-2]**2/(4*t[-1]))/.49
                else:Hess=np.inf
                return R,Hess,t
            return residual
        fit=root(fun,xp,tol=3e-9)
        if max(abs(fun(fit.x)))>1e-6:
            fit=root(fun,np.r_[e,e,params],tol=1e-9)
        if max(abs(fun(fit.x)))>1e-6:
            out.append((np.nan,np.nan,xp));continue
        xp=fit.x
        out.append(fun(xp,True))
    return J,out


if __name__=='__main__':
    for e in (.753,.754,.755):
        for b,c3,c4 in ((.001,.032,-.008),(.02,.025,-.01),(.035,.018,-.009),(.05,.018,-.008),(.065,.012,-.007),(.08,.01,-.007)):
            J,vals=compute(e,b,c3,c4,[.65,.75,.83,.88,.93,.96])
            print(e,b,c3,c4,round(J,7),' '.join('%.5f'%r[0] for r in vals),flush=True)
