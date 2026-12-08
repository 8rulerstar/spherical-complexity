"""Construct and calibrate a quartic one-site law using a fixed rational quadratic multiplier."""
from pathlib import Path
import csv,sys
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import root,brentq
from numpy.polynomial.legendre import leggauss
from flint import arb as A
from enclosure import af
P=Path(__file__).absolute().parent;E=P.parents[1]
sys.path.insert(0,str(E/'pair'))
from rescue import solve
b=.001;k0=.025;e=.75;dd=2.3;hh=1.82;desired=.496
def one(l,g):
    x,w=leggauss(80);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    psi=((x-b-dd)**2-hh)**2
    S=np.log(w)-.5*np.log(2*np.pi)-(x-e)**2/2+l*x+g*x*x-k0*psi;lp=logsumexp(S);p=np.exp(S-lp)
    return np.array([p@x,p@(x*x)]),p@psi,lp
def design():
    fit=root(lambda t:one(*t)[0]-[1.5,2.25+desired],[1.8,-.38],tol=1e-12);g=round(fit.x[1],5)
    l=brentq(lambda l:one(l,g)[0][0]-1.5,.1,4,xtol=5e-15)
    a,Y,lp=one(l,g);M=a[1];v=M-2.25
    J=np.log(2)-e*e/2+lp-l*1.5-g*M+k0*Y
    return l,g,M,Y,J
def build():
    l0,g0,M,Y,J=design()
    print('design',l0,g0,M,M-2.25,Y,J,flush=True)
    x,w=leggauss(48);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    px=((x-b-dd)**2-hh)**2
    s=x[:,None]+x;v2=x[:,None]**2+x*x;dif=(x[:,None]-x)**2
    W=np.log(w)[:,None]+np.log(w)-np.log(2*np.pi)
    qs=[*(np.arange(500)*.002+.001),.9993,.9995]
    xp=np.array([e,e,l0,g0]);xb=xp.copy()
    with (P/'altered-trials.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['q','p','m','l','g','k','bp','bm','bl','bg','numeric_score'])
        for q in qs:
            xb,_,er=solve(e,b,M,q,xb);assert er<1e-7
            # The scalar k is varied smoothly with overlap. The field-window dual
            # must revert to the canonical multiplier at q=0.
            k=k0+.024*q*q
            if q>.96:k=k0+.024*.96**2
            frac=np.array([(1+q)/2,(1-q)/2])
            def eq(t,v=False):
                zp,zm,l,g=t;ms=[];ss=[];ls=[]
                pot=W+l*s+g*v2-k*(px[:,None]+px)
                for z,r in ((zp,q),(zm,-q)):
                    h=pot-.5*np.log(1-r*r)-(s-2*z)**2/(4*(1+r))-dif/(4*(1-r))
                    lp=logsumexp(h);wt=np.exp(h-lp).sum(axis=0);ls.append(lp);ms.append(wt@x);ss.append(wt@(x*x))
                if v:return np.log(2)-frac@np.log(frac)-(zp*zp+zm*zm)/2+frac@ls-3*l-2*g*M+2*k*Y-2*J
                return [ms[0]-2*zp,ms[1]-2*zm,frac@ms-1.5,frac@ss-M]
            if q<.975:
                fit=root(eq,xp,tol=1e-11);assert abs(np.array(eq(fit.x))).max()<1e-7
                xp=fit.x;val=eq(xp,True)
            else:val=np.nan
            wr.writerow([f'{q:.6f}',*xp,k,*xb,val])
if __name__=='__main__':build()
