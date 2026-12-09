"""Numerical finite-bin partner histograms in the Gaussianized conditional coupling."""
import sys,json
from pathlib import Path
from scipy.special import ndtr
from scipy.optimize import minimize
import numpy as np
cfg=json.loads(Path(sys.argv[1]).read_text())
def fl(z):return sum(map(float,z))/2 if isinstance(z,list) else float(z)
e,m,b,L,v,a,t,sc=[fl(cfg[k]) for k in ['depth','mean','margin','upper','variance','rayleigh','bond','scale']]
cuts=np.array(sorted({b,L,*[b+w for w in [.035,.08,.145,.23,.35,.55,.8,1.1,1.5,2.,2.7,3.7] if b+w<L]}))
N=len(cuts)-1
base,wt=np.polynomial.legendre.leggauss(12)
x=(cuts[1:,None]+cuts[:-1,None])/2+base[None,:]*np.diff(cuts)[:,None]/2
ww=wt[None,:]*np.diff(cuts)[:,None]/2*np.exp(-(x-e)**2/2+np.polynomial.polynomial.polyval((x-m)/sc,[0]+[fl(z) for z in cfg['coefficients']]))
ww/=ww.sum();pj=ww.sum(axis=1);x=x.flatten();ww=ww.flatten()
def dual(f,r,T,prior=None):
    q=1-2*f;u=2*f*r;Q=4*f*(1-f);V=Q-(1-t)*u*u/v
    if V<=0:return -100.,None
    sd=np.sqrt(V)
    M=q*x+u*(1+(a-(1-t)*T)*(x-m)/v)
    means=[M+2*f*T,-M+2*(1-f)*T]
    # First/last exponential histogram heights omitted together with a fixed reference bin.
    def obj(params):
        theta=params[:N-1];xi,alpha,lam=params[-3:]
        C=np.exp(np.insert(theta,7,0.))
        probs=[];moments=[]
        for mu,eta in zip(means,[0.,lam]):
            ctr=mu+eta*V
            z=(cuts[None,:]-ctr[:,None])/sd
            c=ndtr(z);d=np.where(z[:,1:]<0,np.diff(c,axis=1), ndtr(-z[:,:-1])-ndtr(-z[:,1:]))
            moment=(ctr-x)[:,None]*d+sd*(np.exp(-z[:,:-1]**2/2)-np.exp(-z[:,1:]**2/2))/np.sqrt(2*np.pi)
            pref=np.exp(eta*(mu-x)+eta*eta*V/2)
            probs.append(pref[:,None]*d);moments.append(pref[:,None]*moment)
        neg=np.exp(np.clip(xi+alpha*(x-m+r),-80,80))
        raw=probs[0]+neg[:,None]*probs[1]
        den=raw@C
        ppn=neg*(probs[1]@C)/den
        w=ww/den;dp=C*(w@raw)-pj
        grad=np.r_[np.delete(dp,7),ww@ppn-f,ww@(ppn*(x-m+r)),w@(neg*(moments[1]@C))]
        return ww@np.log(den)-pj@np.log(C)-f*xi-T*T/2,grad
    initial=np.zeros(N+2) if prior is None else prior
    sol=minimize(obj,initial,jac=True,method='L-BFGS-B',bounds=[(-8,8)]*(N-1)+[(-10,10),(-16,16),(-8,8)],options={'ftol':1e-14,'gtol':1e-8,'maxiter':600})
    return sol.fun,sol.x
if __name__=='__main__':
    for f,r,T in [(.003,1.4,.056),(.005,1.36,.071),(.006,1.348,.082),(.01,1.29,.11)]:
        yy,pars=dual(f,r,T)
        print('at supplied site',f,r,T,yy,pars,flush=True)
