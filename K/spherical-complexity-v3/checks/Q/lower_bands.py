"""Locate numerical dual tilts for nested angular mass caps. The certificate accepts any tilt."""
import numpy as np
from scipy.special import roots_legendre
from math import sqrt,pi,log
g,b,B,A=sqrt(.35),.3,10.4,3.2
gn,gw=roots_legendre(70); u0=(1+gn)/2; gu=gw/2
def dual_angles(E,par,q):
    count=len(par)//2
    K,alpha=par[:2];Ts=np.exp(par[2:count+1]);ws=np.r_[par[count+1:-1],1-sum(par[count+1:-1])];w=alpha*ws
    d=1-K
    if min(w)<=0 or max(Ts)>1.97 or min(Ts)<=0 or not 0<alpha<.7:raise ValueError()
    bp=[]
    for t in Ts:
        y=(t*u0)**2
        md=y*np.sqrt(4-y)*gu*t/pi
        bp.append([sum(md),sum(md*y),sum(md*y*y)])
    bp=np.array(bp);heights=w/bp[:,0]
    dy=(1-alpha)*d + sum(heights*bp[:,1]);a=2-dy
    vv=(1-alpha)*(d+d*d)+sum(heights*bp[:,2])-dy**2
    cuts=np.sort(np.r_[0,Ts,.04,.12,.4,1,2])
    t=(cuts[:-1,None]+np.diff(cuts)[:,None]*u0).ravel();y=t*t
    mass=(np.diff(cuts)[:,None]*gu).ravel()*(t*t*np.sqrt(4-t*t)/pi)
    fa=(1-alpha)*d/(y*(d*d+K*y)); plus=(heights[:,None]*(t[None,:]<Ts[:,None])).sum(axis=0);f=fa+plus
    logf=log(1-alpha)+log(d)-(1+K*K)/2 + mass@np.log1p(plus/fa)
    rad=(6*E-4*g*a)/sqrt(B)
    if rad<2: om=rad*rad/4-.5
    else: tt=2/(rad+sqrt(rad*rad-4));om=tt*tt/2-log(tt)
    J=(1+log(B/(6*b)))/2+om-(E-g*a)**2/(2*b)-.7*vv/(6*b)+logf/2
    F=(1+log(B/A))/2+om-(E-g*a)**2/(2*b)-a*a/4
    m1sq=(1-alpha)**2*d*d/(1-K*K)+mass@(y*y*plus*(2*fa+plus))
    R=abs(E+g*a-4*g);q=np.asarray(q,float)
    P=(4*g*R/b*y+4*g*g/(6*b)*y*y)
    q5=q[:,None]**5
    lam=.5-4*g*g*5/(6*b)*q[:,None]**4*m1sq
    low=np.full(len(q),-.2);hi=np.ones(len(q))
    for kk in range(45):
        gam=(low+hi)/2
        h=f*(gam[:,None]+q5*P);hyp=np.hypot(lam,h)
        x=h/(lam+hyp); qi=(x*f)@mass
        above=qi>q;hi=np.where(above,gam,hi);low=np.where(above,low,gam)
    psi=h*x-lam*np.log1p((h/(hyp+lam))*h/(2*lam))
    obj=-np.log1p(-q**10)/2+R**2/b*q**6-gam*q+psi@mass
    return J,F,a,obj,gam
