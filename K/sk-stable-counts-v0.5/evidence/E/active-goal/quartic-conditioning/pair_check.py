"""Numerical central entropy chart and exact tensor contraction for two projected edge spins."""
from fractions import Fraction
from itertools import product
import numpy as np
from scipy.special import roots_legendre, ndtr
from scipy.optimize import root
from math import sqrt, pi, exp, log1p

def tensor_check(t):
    # Sum all 2^8 index pairs in the whitened fourth-tensor contraction.
    one=Fraction(1)
    L=((one,t),(t,one))
    inv=((one/(1-t*t),-t/(1-t*t)),(-t/(1-t*t),one/(1-t*t)))
    inds=list(product(range(2),repeat=4))
    def coeff(idx):
        h=k=one
        for i in idx:h*=L[i][0];k*=L[i][1]
        return h+k
    total=0
    for a in inds:
        for b in inds:
            term=coeff(a)*coeff(b)
            for i,j in zip(a,b):term*=inv[i][j]
            total+=term
    assert total==2*(1+t**4)
    target=total/48
    strict=target-Fraction(1,24)
    assert strict==t**4/24 and strict!=t**2/24
for t_ in (Fraction(1,4),Fraction(1,2),Fraction(3,4)):
    tensor_check(t_)

def scalar(p):
    def fn(vec):
        d,t=vec;m=2-d;s=p*d/(1-p);v=d*(1+s);alpha=1+s*s/v
        mills=exp(-t*t/2)/sqrt(2*pi)/ndtr(t); h=t+mills
        return [h/sqrt(alpha)-m,(1-mills*h)/alpha-v]
    res=root(fn,[.656,1.089],tol=1e-12)
    assert max(map(abs,fn(res.x)))<3e-15
    d,t=res.x;m=2-d;s=p*d/(1-p);v=d*(1+s);alpha=1+s*s/v
    return m,v,t,alpha,d/np.sqrt(v)

def chart(p,theta):
    q=p*theta;m,v,t,alpha,D=scalar(p);k=1+D*D
    nodes,w=roots_legendre(80);h=8*(nodes+1);w=w*8*np.sqrt(alpha/(2*pi))*np.exp(-(np.sqrt(alpha)*h-t)**2/2)/ndtr(t)
    X=(h-m)/np.sqrt(v);w=w/w.sum()
    assert abs(X@w)<2e-13 and abs((X*X)@w-1)<2e-13
    x,y=np.broadcast_arrays(X[:,None],X[None,:]);prodw=(w[:,None]*w[None,:]).ravel()
    x=x.ravel();y=y.ravel()
    target=np.array([0,0,2*D*q,D*D*q]); parity=(1,-1)
    blocks=[np.array([x+y,x*x+y*y-2,s*(x+y),s*x*y]) for s in parity]
    def scored(tilt,jac=False):
        err=-target.copy();der=np.zeros((4,4))
        for s,B in zip(parity,blocks):
            ww=prodw*np.exp(tilt@B);ww/=ww.sum(); mean=B@ww;pp=(1+s*q)/2
            err+=pp*mean;centered=B-mean[:,None]
            der+=pp*(centered*ww)@centered.T
        return der if jac else err
    lam=root(scored,[0,0,q*D,q*D*D],jac=lambda t:scored(t,True),tol=1e-12).x
    assert abs(scored(lam)).max()<1e-13
    saddle=lam@target
    z2=z4=0.
    L=np.array([[1,theta],[theta,1.]])
    M=np.linalg.solve(np.array([[1,k*q],[k*q,1]]),L)
    for s,B in zip(parity,blocks):
        pp=(1+s*q)/2; u=lam@B; ww=prodw*np.exp(u); ww/=ww.sum()
        saddle-=pp*log1p(np.dot(prodw,np.expm1(u)))
        sig=(1+D*x)*M[0,0]+s*(1+D*y)*M[1,0]
        z2+=pp*(ww@(sig*sig));z4+=pp*(ww@(sig**4))
    H4=z4-3*z2*z2
    k4=w@((1+D*X)**4)-3*k*k
    G=-.5*log1p(-2*D**2*q*q/(1-q*q)+(D**2*q*q/(1-q*q))**2-(D*D*q/(1-q*q))**2)
    spin=-.5*((1+q)*log1p(q)+(1-q)*log1p(-q))
    raw=spin-.5*log1p(-q*q)+G-saddle
    predicted=k4*k4*theta**4/24
    cost_pair=H4*H4/(24*(1+theta**4))
    return raw/p**4,predicted,H4/k4,1+theta**4,cost_pair-k4*k4/24

if __name__=='__main__':
    for t in (.25,.5,.75):
        ratios=[]
        for p in (.024,.012,.006,.003):
            raw,pred,h,target,net=chart(p,t)
            print('theta',t,'mass',p,'raw/p^4',raw,'limit at those row moments',pred,'row cumulant ratio',h,'target',target,'net marginal cost coefficient',net)
            ratios.append(abs(h-target))
        assert all(a>b for a,b in zip(ratios,ratios[1:]))
    print('Rational tensor tests pass, replacing theta^4 by theta^2 rejects each altered contraction.')
