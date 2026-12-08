"""Numerical search for two independent cubic and quartic tests."""
from pathlib import Path
import numpy as np,sys,csv,math
from scipy.optimize import root,minimize
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp, xlogy
P=Path(__file__).absolute().parent;E=P.parents[1];sys.path.insert(0,str(E/'pair'))
from rescue import one
def trial(b,q,sl=1.e-5):
    e=.75; v=.5-sl;l0,g0,J,M=one(e,b,sl);d0=1.5;sd=.7
    n=54;x,w=leggauss(n);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    xx=(x-d0)/sd;fun=np.stack([x,x*x,xx**3,xx**4]);W=[]
    for p in fun:W.append(p[:,None]+p)
    xxsum=x[:,None]+x;dif=(x[:,None]-x)**2
    rowlog=np.log(w)-np.log(2*np.pi)/2
    p=np.exp(rowlog-(x-e)**2/2+l0*x+g0*x*x-logsumexp(rowlog-(x-e)**2/2+l0*x+g0*x*x));target=fun@p
    wt=np.array([(1+q)/2,(1-q)/2]);base=rowlog[:,None]+rowlog-0.5*np.log(1-q*q)
    def ev(t,full=False):
        zz=t[:2];params=t[2:]
        pot=base.copy()
        for h,co in zip(params,W):pot+=h*co
        moment=[];press=[]
        for z,r in zip(zz,(q,-q)):
            S=pot-(xxsum-2*z)**2/(4*(1+r))-dif/(4*(1-r))
            lp=logsumexp(S);pp=np.exp(S-lp).sum(axis=0)
            press.append(lp);moment.append(fun@pp)
        mom=np.array(moment)
        if full:return math.log(2)-wt@np.log(wt)-zz@zz/2+wt@press-2*params@target-2*J
        return np.r_[mom[:,0]-2*zz,wt@mom-target]
    ans=root(ev,[.8,.4,1.2,-.3,0,-.005]); assert abs(ev(ans.x)).max()<1e-7
    zp,zm,l,g,c3,c4=ans.x
    if c4<0:
        c=-c3/(4*c4)
        shape=d0-b+c*sd
        h=0
        k=-c4/sd**4
        L=l-3*c3*d0**2*(-1)/sd**3+4*c4*(-d0)**3/sd**4-4*k*(b+shape)**3
        # Use coefficient comparison directly with polynomials.
        from numpy.polynomial import Polynomial as Poly
        X=Poly([0,1]);V=l*X+g*X**2+c3*((X-d0)/sd)**3+c4*((X-d0)/sd)**4
        quadratic=V+k*((X-b-shape)**2-h)**2
        L,G=quadratic.coef[1:3]
        assert max(map(abs,quadratic.coef[3:]),default=0)<1e-7
        H=2*g-3*c3**2/(4*c4*sd**2)
        return ev(ans.x,True), [zp,zm,L,G,k,shape,h],H
    return ev(ans.x,True),list(ans.x),np.inf
if __name__=='__main__':
    for b in (.02,.03,.04,.042,.044,.05,.055,.06):
        print(b,[(q,*[float(x) for x in (v,H)],p[5],p[4]) for q in (.73,.77,.79,.82,.85,.88) for v,p,H in [trial(b,q)]],flush=True)
