"""Minimize exponential tests of the exact signed-block energy sums."""
from partner import data,m,v,a,b,J
from math import sqrt
import numpy as np
from scipy.special import log_ndtr
from scipy.optimize import root

def obj(q,z,dat,ret=False):
    eta,r,T,alpha,lp,lm=z
    x,w=dat; f=(1-q)/2;Q=1-q*q
    base=q*x+2*f*r*(1+a*(x-m)/v)
    ss=np.array([[1.],[-1.]])
    mus=ss*base+(1-ss*q)*T
    lam=np.array([[lp],[lm]])
    cs=(mus+Q*lam-b)/sqrt(Q)
    logs=log_ndtr(cs)+lam*(mus-x)+.5*Q*lam**2
    logs[1]+=eta+alpha*(x-(m-r))
    part=np.logaddexp(*logs)
    pp=np.exp(logs-part)
    dm=lam+np.exp(-.5*cs**2-.5*np.log(2*np.pi)-log_ndtr(cs))/sqrt(Q)
    rh=2*f*(1+a*(x-m)/v)
    grads=np.array([pp[1]@w-f,(pp[1]*alpha+np.sum(pp*dm*ss*rh,axis=0))@w,
                  np.sum(pp*dm*(1-ss*q),axis=0)@w-T,(pp[1]*(x-(m-r)))@w,
                  *((pp*(mus+Q*dm-x))@w)])
    if ret:return part@w-f*eta-T*T/2,grads
    return grads

if __name__=='__main__':
    qlist=[.82,.88,.92,.94,.95,.96,.97,.98,.985,.99,.995,.997,.999,.9997]
    start=[-.5,.64,.35,.13,0,0];dat=data(180)
    for q in qlist:
        if q>.995:start[1]=m-b-min(.12,4*(1-q))
        sol=root(lambda x:obj(q,x,dat),start,tol=1e-11)
        if max(abs(obj(q,sol.x,dat)))<1e-6:start=sol.x.copy()
        val,grad=obj(q,sol.x,dat,True)
        print(q,round(val-J,9),*np.round(sol.x,5),'res',max(abs(grad)))
