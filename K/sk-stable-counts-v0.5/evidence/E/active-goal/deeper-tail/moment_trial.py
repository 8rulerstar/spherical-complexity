"""Conditional neighbor test of the two signed block energy means and its variance."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parents[1]/'deep-cover'))
from partner import data,m,v,a,b,J
from math import sqrt
import numpy as np
from scipy.special import log_ndtr,logsumexp
from scipy.optimize import root
def fun(f,z,dat,individual=False):
    r,T,alpha,lp,lm,g=z
    x,weight=dat;w=np.log(weight)
    q=1-2*f; Q=4*f*(1-f)
    base=q*x+2*f*r*(1+a*(x-m)/v)
    sg=np.array([[1.],[-1.]])
    mu=sg*base+(1-sg*q)*T
    l=np.array([[lp],[lm]])
    den=1-2*g*Q
    lmom=l+2*g*(mu-m)
    yn=mu+Q*lmom/den
    lp=l*(mu-x)+g*((mu-m)**2-(x-m)**2)-np.log(den)/2+Q*lmom**2/(2*den)+log_ndtr((yn-b)*sqrt(den/Q))
    lp[1]+=alpha*(x-m+r)
    pp=logsumexp(lp+w,axis=1)
    h=-f*np.log(f)-(1-f)*np.log1p(-f)
    if individual:return pp
    return h+(1-f)*pp[0]+f*pp[1]-T*T/2
def deriv(f,z,dat):
    eps=1e-5
    return np.array([(fun(f,z+d,dat)-fun(f,z-d,dat))/(2*eps) for d in np.eye(len(z))*eps])
if __name__=='__main__':
    dat=data(148)
    init=[1.28,.12,.003,.01,1.85,-.1]
    for f in (.012,.01,.009,.008,.007,.006,.005,.004,.003,.002,.001,.0005,.0002,.0001,.00003):
        sol=root(lambda x:deriv(f,x,dat),init,tol=1e-7)
        if max(abs(deriv(f,sol.x,dat)))<1e-7:init=sol.x.copy()
        print(f,fun(f,sol.x,dat),*np.round(sol.x,5),max(abs(deriv(f,sol.x,dat))))
