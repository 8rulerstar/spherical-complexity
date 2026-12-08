"""Exact small cube channel check and independent floating full-precision tree trial."""
from itertools import product
from math import comb,log,log1p,sqrt,pi
import numpy as np
from scipy.special import ndtr,xlogy
from path_scout import path
from trials import Trial
from deficient import spec
from scipy.special import logsumexp
H=lambda x:-xlogy(x,x)-xlogy(1-x,1-x)
def finite():
    n=4;k=2
    A=np.array([[0,.40,.16,.30],[.40,0,.2,.14],[.16,.2,0,.31],[.30,.14,.31,0]])
    x=np.ones(n);h=x*(A@x);p0=np.array([.11,.08,.0,.0]);p=.04*np.exp(-1.6*h);p/=np.mean(np.exp(-1.6*h))
    tuples=np.array(list(product([0,1],repeat=n*(k+1))),dtype=int).reshape(-1,k+1,n)
    raw=np.array([p0,p,p])
    prob=np.prod(np.where(tuples,raw,1-raw),axis=(1,2))
    spins=np.where(tuples,-1.,1.);Y=spins.copy();Y[:,1:]*=spins[:,[0]];Y*=x
    assert abs(prob.sum()-1)<1.e-12
    assert abs((-xlogy(prob,prob).sum())-(H(p0).sum()+k*H(p).sum()))<1.e-12
    r=p0+p-2*p0*p
    E=np.einsum('l,lsj,jm,lsm->s',prob,Y,A,Y)/(2*n)
    wanted=np.array([((x*(1-2*z))@A@(x*(1-2*z)))/(2*n) for z in [p0,r,r]])
    assert max(abs(E-wanted))<1e-13
    G=np.einsum('l,lsi,lti->st',prob,Y,Y)/n
    assert abs(G[0,1]-(1-2*p.mean()))<1.e-12
    assert abs(G[1,2]-(1-4*p.mean()+4*(p*p).mean()))<1e-12
    bad=1-2*(p.mean()+p0.mean()-2*(p0*p).mean())
    assert abs(G[0,1]-bad)>.01
    print('enumerated',len(prob),'flip tuples. Energy, conditional entropy and overlap checks passed. Independent-reference overlap rejected.')
def rate():
    e=.760;B=5.30544;k=7;b=.13*B;b0=B-k*b;Q=.94264;f=.0001622714;L=.200643;z=.0005667622
    th=.03621;p0=.000340615;rh=.50509;K=2.001;a=.351002;bhi=.537821;zt=2.095
    S=Trial(e,den=273,path=path([B,1.00283,Q],e));qs=S.q;ms=S.c
    P=S.rec(z,b,k)+B*B*(1-Q)**2/4-B*np.dot(ms,np.diff(qs**2))/4-B*e
    g=2*(f-f*f/L)
    gain= -k*f*np.log(z)-2*k*f*b0*b*(1-f-Q)-2*comb(k,2)*g*b*b*(1-g-Q)+k*(f*np.log(f/L)-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)
    row=th*zt*zt+2*zt*np.exp(-zt*zt/2)/np.sqrt(2*pi)+2*(1-zt*zt)*ndtr(-zt)+.0001
    sag=2*np.sqrt(H(.0001)+.0001*np.log(201))+.0001
    bias=16*((np.sqrt(row)+sag)/.99)**2*th*p0*p0/(rh*a)**2
    noise=1.0001*th/row*ndtr(-(1-rh)*a/(4*np.sqrt(p0*(1-p0)*row)))
    credit=th*(H(p0)-2*B*p0*(bhi+K*p0))-H(bias+noise)
    raw=P+gain-credit+4*K*k*b*th*p0*f/L
    x,w=spec(e);mean=2*e;lap=.02755893403534405+logsumexp(np.log(np.maximum(w,1.e-300))-.142374*(x-mean)+.649489*(L-np.exp(-2*b*x)))
    assert .02524551<raw<.025245751 and .02524344<lap<.02524346
    print('independent floating rich',raw,'Laplace deficient',lap,'decoder debit',credit)
if __name__=='__main__':finite();rate()
