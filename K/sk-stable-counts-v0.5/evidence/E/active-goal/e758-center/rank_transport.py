"""A feasible Gaussian-by-field trial by conditional probability transforms; floating point."""
import argparse
import sys
from pathlib import Path
from math import sqrt, pi, log
import numpy as np
from scipy.special import ndtr, ndtri, roots_hermitenorm
from scipy.optimize import brentq, minimize_scalar
from scipy.interpolate import CubicSpline
from haar_gate import Gate

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'e758-middle'))
import full


def run(n, step, order, herm_degree, use_certified=False):
    q=.97
    if use_certified:
        sys.path.insert(0,str(ROOT/'e758-frame')); import screen
        u,p,prob,x,y=screen.raw(); ex=np.nan
    else:
        ex,x,y,_,_,_,_,p,prob,u,*_=full.fit(q,(.0504,.8614),n,False,True)
    g=Gate(q,x,y,full.m,full.v,full.a,full.t)
    signed=np.array([1.,-1.]); f=(1+signed*q)/2
    pp=np.asarray(prob)*f[:,None,None]; ns=len(u)
    gh,wt=roots_hermitenorm(order); wt=wt/sqrt(2*pi)
    hh=np.polynomial.hermite_e.hermevander(gh,herm_degree)
    for j in range(2,herm_degree+1):hh[:,j]/=sqrt(float(np.math.factorial(j))) if hasattr(np,'math') else __import__('math').sqrt(float(__import__('math').factorial(j)))
    coeffmat=hh*wt[:,None]
    Z0=g.gram
    def components(d0,k0):
        c=np.array([0,d0,0,k0]); b=np.linalg.solve(Z0,c); sd0=sqrt(1-c@b)
        m=(b[0]+signed[:,None,None]*b[1]+u[None,:,None]*b[2]+signed[:,None,None]*u[None,None,:]*b[3])/sd0
        pgh=np.empty((2,ns,ns,herm_degree+1));herm_entropy=0.
        for i in range(ns):
            means=m[:,i,:];weights=pp[:,i,:].ravel()/p[i]
            low=min(means.min()+gh.min(),-11.+means.min())-.25; high=max(means.max()+gh.max(),11.+means.max())+.25
            dom=np.linspace(low,high,int(np.ceil((high-low)/step))+1)
            diff=dom[:,None]-means.ravel(); midpoint=np.searchsorted(dom,0)
            C1=ndtr(diff[:midpoint])@weights; C2=ndtr(-diff[midpoint:])@weights
            transform=np.concatenate((ndtri(C1),-ndtri(C2)))
            assert np.all(np.isfinite(transform))
            density=(np.exp(-.5*diff**2)@weights)/sqrt(2*pi)
            herm_entropy-=p[i]*np.trapezoid(density*np.log(density),dom)
            xx=means[:,:,None]+gh
            pgh[:,i,:,:]=CubicSpline(dom,transform)(xx)@coeffmat
        m0=pgh[:,:,:,0]; own_mean=np.sum(pp*m0)
        dk=np.array([np.sum(pp*signed[:,None,None]*m0),np.sum(pp*signed[:,None,None]*u[None,None,:]*m0)])
        series=np.sum(pp[:,:,:,None]*signed[:,None,None,None]**(np.arange(herm_degree+1)+1)*(pgh*np.swapaxes(pgh,1,2)),axis=(0,1,2))
        assert abs(own_mean)<2e-7,own_mean
        return dk,herm_entropy-.5*log(2*pi*np.e),series

    _,kp=0.,minimize_scalar(lambda k:g.raw(k)[0],bounds=(.02,.09),method='bounded').x
    c=self_c=np.array([0.,g.d,0.,kp]); D=np.column_stack((c,c[[1,0,3,2]])); Gproj=D.T@np.linalg.solve(Z0,D)
    raw_cost,raw_l=g.raw(kp); raw_corr=(raw_l-Gproj[0,1])/(1-Gproj[0,0]); print('ungated q,x,y,d, raw and k,l,rho',q,x,y,g.d,raw_cost,kp,raw_l,raw_corr,flush=True)
    def numer(k0):
        hist={}
        def comp(dd):
            if dd not in hist: hist[dd]=components(dd,k0)
            return hist[dd]
        d0=brentq(lambda dd: comp(dd)[0][0]-g.d,g.d-.01,g.d+.01,xtol=2e-11)
        (d,k),dentropy,coefs=comp(d0)
        c=np.array([0,d,0,k]);C=np.column_stack((c,c[[1,0,3,2]]));proj=C.T@np.linalg.solve(Z0,C)
        sig=1-proj[0,0]
        sg,r,A=g.components();H=(g.a+sg*(sqrt(g.v)*g.x+g.a*g.y+sqrt(g.t)*k)-A)/r
        def get(rho,detail=False):
            ell=np.polynomial.polynomial.polyval(rho,coefs)
            zr=ell-proj[0,1]; T=np.array([sig+zr,sig-zr]); S=g.t*T/r
            if min(S)<=0:return np.inf
            raw=np.sum(H*H/4+(S-1-np.log(S))/2)
            angle=.5*log(np.prod(T)/(1-rho*rho))+2*dentropy
            if detail:return raw,angle,ell
            return raw+angle-raw_cost
        op=minimize_scalar(get,bounds=(max(-.999,raw_corr-.05),min(.999,raw_corr+.05)),method='bounded',options={'xatol':1e-13});rho=op.x;raw,ang,ell=get(rho,True)
        print('params d0, k0, rho',d0,k0,rho,'actual d,k,l',d,k,ell,'raw, individual-angle, total-gate-cost-increase',raw,ang,op.fun,'residual pair excess',ex-op.fun,flush=True)
        assert min(abs(d-g.d),1)<1e-7
        return op.fun
    numer(kp); return ex


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=48);ap.add_argument('--step',type=float,default=.08);ap.add_argument('--order',type=int,default=24);ap.add_argument('--degree',type=int,default=12);ap.add_argument('--certified-row',action='store_true');a=ap.parse_args()
    run(a.n,a.step,a.order,a.degree,a.certified_row)
