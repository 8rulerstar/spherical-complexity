"""Floating finite histogram and fugacity screening for conditional partner rows."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.special import ndtr,expit
from scipy.optimize import differential_evolution,minimize,brentq
g=json.loads(Path(sys.argv[1]).read_text())
def val(x):
    if isinstance(x,list):return sum(float(i) for i in x)/len(x)
    return float(x)
m,e,b,L,w,v,a,tau=[val(g[z]) for z in ['mean','depth','margin','upper','scale','variance','rayleigh','bond']]
x,ww=np.polynomial.legendre.leggauss(96);x=(b+L)/2+(L-b)/2*x
u=(x-m)/w
weights=ww*np.exp(-(x-e)**2/2+np.polynomial.polynomial.polyval(u,[0.]+[val(c) for c in g['coefficients']]))
weights/=weights.sum()
alphas=np.array([0.,.25,.5,1.,2.,4.,-1.,-3.])
def point(f,r,T,details=False):
    q=1-2*f;Q=4*f*(1-f);u=2*f*r
    if u**2/v>Q:return -1.
    D=Q-(1-tau)*u*u/v;sd=np.sqrt(D)
    mu=q*x+u*(1+(a-(1-tau)*T)*(x-m)/v)
    Mplus=mu+(1-q)*T;Mminus=-mu+(1+q)*T
    yes=ndtr((Mplus-b)/sd)
    h=-f*np.log(f)-(1-f)*np.log1p(-f)
    base=h-(1-f)*np.dot(weights,1-yes)-T*T/2
    best=2.;chosen=()
    for eta in [0.,1.5]:
        no=ndtr((Mminus-b+eta*D)/sd)*np.exp(eta*(Mminus-x)+eta*eta*D/2)
        V=np.exp(alphas[:,None]*(x-m+r))*no
        row=base+f*np.log(V@weights)
        ibest=np.argmin(row);alpha=alphas[ibest]
        naive=row[ibest]
        if naive<best:best=naive;chosen=(eta,alpha,0)
        if details or direct:
            for alpha in ([alpha,alpha-.5,alpha+.5] if details else [alpha]):
                V=np.exp(alpha*(x-m+r))*no
                z=f*np.dot(weights,yes)/((1-f)*np.dot(weights,V))
                logz=np.log(z)
                quot=np.divide(V,yes,out=np.zeros_like(yes),where=yes>0)
                for it in range(6):
                    z=np.exp(logz);p=z*quot/(1+z*quot)
                    var=weights@(p*(1-p))
                    if var<1e-10:break
                    logz-=np.clip((weights@p-f)/var,-1.,1.)
                row2=weights@np.log(yes+np.exp(logz)*V)-f*logz-T*T/2
                if row2<best:best=row2;chosen=(eta,alpha,logz)
    return (best,chosen) if details else best
for direct in [False,True]:
    for f in [.001,.003,.006,.008,.01]:
        def objective(z):return -point(f,*z)
        res=differential_evolution(objective,[(m-L,m-b),(-.35,.35)],tol=4e-8,popsize=6,seed=7)
        print(direct,f,res.x,-res.fun,point(f,*res.x,True),flush=True)
