"""Symmetric full-marginal primal using a common row scaling across the two overlap blocks."""
import numpy as np
from scipy.special import roots_legendre,logsumexp
from scipy.optimize import root
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent.parent/'second-residual'))
import pair
e=.758;m=2*e;v=.544702;a=-.125739;t=.99;r=np.sqrt(v)
def law(n,binned=False):
    b=.0054;L=5.2504;zz,ww=roots_legendre(n if not binned else 16)
    if binned:
        cut=np.linspace(b,L,n+1);x=cut[:-1,None]+np.diff(cut)[:,None]*(zz+1)/2
        mass=ww*np.diff(cut)[:,None]/2
    else:x=b+(zz+1)*(L-b)/2;mass=ww*(L-b)/2
    T=(x-m)/.7
    c=[.2626823101840736+.00014,-.0662724148545,.0555771,-.033772,.00923232,-.000894866]
    weight=mass*np.exp(-(x-e)**2/2+np.polynomial.polynomial.polyval(T,[0,*c]))
    if binned:
        w=weight.sum(axis=1);x=(x*weight).sum(axis=1)/w
    else:w=weight
    return w/w.sum(),(x-m)/r
def base(q,A,C):
    f=np.array([(1+q)/2,(1-q)/2]);Q=1-q*q
    b0=-f@np.log(f)-np.log(2)-np.log(Q)/2+(-v*q*q+m*r*q*A+v*q*C)/Q+v*(1+q*q)*A*A/(2*Q**2)
    db=np.array([m*r*q/Q+v*(1+q*q)*A/Q**2,v*q/Q])
    g,dg,eta,lam=pair.gate(q,A,C,m,v,a,t)
    return b0+g,db+dg,eta,lam
def fit(q,initial,n=90,binned=False,keep=False):
    u,Z=law(n,binned);f=np.array([(1+q)/2,(1-q)/2]);nm=len(u)
    mean=(Z[:,None]+Z)/2;prod=Z[:,None]*Z
    lu=np.log(u);h=np.zeros(nm);exclude=np.argmax(u)
    mask=np.arange(nm)!=exclude
    def calc(ac,ret=False):
        nonlocal h
        A,C=ac; raw,cost,eta,lam=base(q,A,C)
        lin=cost[0]*mean+cost[1]*prod
        def get(h,second=False):
            Hv=h[:,None]+h+lu[:,None]+lu
            ln=[Hv+lin,Hv-lin]
            psi=np.array([logsumexp(z) for z in ln])
            pp=[np.exp(z-y) for z,y in zip(ln,psi)]
            pa=np.array([z.sum(axis=1) for z in pp]);p=f@pa
            if not second:return p,psi,pp
            K=np.diag(p)+f[0]*pp[0]+f[1]*pp[1]-2*(pa.T*f)@pa
            return K,p
        for it in range(125):
            K,p=get(h,True);err=np.max(abs(p/u-1))
            if err<1e-11:break
            dx=np.zeros(nm)
            if err>.5:
                dx=np.log(u/p);dx-=dx[exclude]
            else:dx[mask]=np.linalg.solve(K[mask][:,mask],(u-p)[mask])
            h+=dx
        else:raise ValueError(('scaling',err))
        p,ps,pp=get(h);sg=f[0]*pp[0]-f[1]*pp[1]
        resid=np.array([np.sum(sg*mean)-A,np.sum(sg*prod)-C])
        if not ret:return resid
        kl=2*h@u+cost@ac-f@ps
        result=(raw-kl,A,C,eta,lam,np.max(abs(p-u)),max(abs(resid)))
        return (*result,u,pp,Z,h.copy(),cost.copy()) if keep else result
    rs=root(calc,initial,tol=1e-9)
    assert max(abs(calc(rs.x)))<4e-8,(q,rs.message,rs.fun)
    return calc(rs.x,True)
if __name__=='__main__':
    points={.7:(.24,.38),.74:(.23,.41),.9:(.14,.65),.94:(.09,.758),.96:(.065,.824),.97:(.0504,.861),.98:(.0352,.902),.985:(.027,.924),.99:(.0186,.947)}
    for q,x in points.items():
        for n,binned in [(72,False),(96,False),(128,True),(256,True)]:
            print(q,n,binned,*fit(q,x,n,binned),flush=True)
