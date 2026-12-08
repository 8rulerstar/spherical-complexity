"""Refine the near-diagonal rayleigh-gated stationary branch with conditional Gaussian coordinates."""
import numpy as np
from scipy.special import roots_legendre,logsumexp
from scipy.optimize import root
from rayleigh import gate

m,e,b,v,k3,k4,a=1.51,.755,.055,.537,.076,-.0142,-.139
g=-.131386205766;l=.26290415929043
upper=8.5
def basis(x):
    u=(x-m)/.7
    return np.array([u,u*u,u**3,u**4])
def solve(n,nin,cut,qs,start=None):
    node,wo=roots_legendre(n);inn,wi=roots_legendre(nin)
    x=b+(1+node)*(upper-b)/2
    wo=np.log(wo*(upper-b)/2)
    B=basis(x)
    p0=np.array([l,g,k3,k4])
    lp0=wo-.5*np.log(2*np.pi)-(x-e)**2/2+p0@B
    tar=B@np.exp(lp0-logsumexp(lp0))
    J=np.log(2)-e*e/2+logsumexp(lp0)-p0@tar
    xp=start
    for q in qs:
        fr=np.array([(1+q)/2,(1-q)/2])
        rg=np.array([q,-q]);sg=np.array([1.,-1.])
        W=np.sqrt(1-q*q)
        def ev(t,ret=False):
            A,C=t[-2:];z=(m+sg*A*np.sqrt(v)/(1+sg*q))*.5
            G,grad,mu,S=gate(q,A,C,m,v,a)
            mean=[];mom=[];cov=[];press=[]
            for i in range(2):
                yc=z[i]+rg[i]*(x-z[i])
                lo=np.maximum(-cut,(b-yc)/W);hi=np.minimum(cut,(upper-yc)/W)
                bad=lo>=hi
                lo[bad]=-.1;hi[bad]=.1
                h=lo[:,None]+(hi-lo)[:,None]*(1+inn)*.5
                y=yc[:,None]+W*h
                BY=basis(y)
                mid=(x[:,None]+y)*.5
                cross=(x[:,None]-m)*(y-m)
                pot=t[:4]@B
                ly=(np.tensordot(t[:4],BY,axes=(0,0))+pot[:,None]+sg[i]*(grad[0]*mid/np.sqrt(v)+grad[1]*cross/v))
                lp=(wo[:,None]-(x-z[i])[:,None]**2/2+np.log(wi)+np.log((hi-lo)/2)[:,None]-
                    h*h/2-np.log(2*np.pi)+ly)
                lp[bad,:]=-np.inf
                zz=logsumexp(lp);p=np.exp(lp-zz)
                press.append(zz);mean.append(np.sum(p*mid))
                mom.append((B@p.sum(axis=1)+np.einsum('ij,kij->k',p,BY))/2)
                cov.append(np.sum(cross*p))
            resid=np.r_[fr@np.array(mom)-tar,A-(fr@(sg*np.array(mean))-q*m)/np.sqrt(v),C-fr@(sg*np.array(cov))/v]
            if ret:
                R=np.log(2)-fr@np.log(fr)+fr@press-z@z/2-2*t[:4]@tar-grad[0]*(A+q*m/np.sqrt(v))-grad[1]*C+G-2*J
                return R,mu,A,C,G
            return resid
        starts=[xp,np.r_[p0,(.12 if q<.95 else 1.9*(1-q)),max(.3,1-5*(1-q))]]
        for x0 in starts:
            if x0 is None:continue
            sol=root(ev,x0,tol=1e-10)
            if max(abs(ev(sol.x)))<3e-7:break
        else: raise ValueError((n,q,sol.x,ev(sol.x)))
        xp=sol.x.copy()
        print(n,q,*ev(xp,True),flush=True)
if __name__=='__main__':
    qs=[.88,.92,.95,.97,.985,.99,.995,.997,.998,.999,.9993,.9995,.9997]
    for p in [(105,74,17),(155,96,23)]:
        solve(*p,qs)
