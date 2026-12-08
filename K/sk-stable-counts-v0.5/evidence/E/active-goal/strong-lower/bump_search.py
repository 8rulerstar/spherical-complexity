"""Floating bounded extra field observables for the directly translated .75 law."""
from pathlib import Path
import csv, math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
from scipy.optimize import root
P=Path(__file__).absolute().parent
def trial(e,q,loc,width,initial=None):
    c=2*(e-.75);b=.001+c;g0=-.3549;k0=.025;l0=1.73167660581226+c*(.5-2*g0);J=.01029223657874+.75**2-e*e
    x,w=leggauss(55);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    psi=((x-b-2.3)**2-1.82)**2
    bump=np.exp(-((x-b-loc)/width)**2/2)
    V=np.stack([x,x*x,psi,bump])
    lw=np.log(w)-.5*np.log(2*np.pi);h=lw-(x-e)**2/2+l0*x+g0*x*x-k0*psi;pp=np.exp(h-logsumexp(h));targ=V@pp
    delta=x[:,None]-x;sx=x[:,None]+x
    W=lw[:,None]+lw-.5*np.log(1-q*q)
    frac=np.array([(1+q)/2,(1-q)/2])
    def eq(T,value=False):
        z1,z2,*coeff=T;u=np.array(coeff)@V;pot=W+u[:,None]+u
        ls=[];m=[]
        for z,r in ((z1,q),(z2,-q)):
            d=pot-(sx-2*z)**2/(4*(1+r))-delta**2/(4*(1-r))
            lp=logsumexp(d);w=np.exp(d-lp).sum(axis=0);m.append(V@w);ls.append(lp)
        if value:return np.log(2)-frac@np.log(frac)-(z1*z1+z2*z2)/2+frac@ls-2*np.array(coeff)@targ-2*J
        return np.r_[m[0][0]-2*z1,m[1][0]-2*z2,frac@np.array(m)-targ]
    ans=root(eq,[.82,.25,1.4,-.32,-.04,0] if initial is None else initial,tol=1e-10)
    if abs(eq(ans.x)).max()>1e-7:return None
    z,y,l,g,minus_k,theta=ans.x
    # Gaussian bump curvature lies in [-1,2 exp(-1.5)] / width^2.
    H=2*g-4*1.82*minus_k+(theta*2*np.exp(-1.5) if theta>0 else -theta)/width**2
    return eq(ans.x,True),H,ans.x
if __name__=='__main__':
    arr=[]
    for loc in (0,.15,.3,.5,.8,1.,1.4,2.,2.5,3.,3.5):
        for sd in (.25,.4,.65,.9):
            v=trial(.7507,.86,loc,sd)
            if v and v[1]<0:arr.append((v[0],loc,sd,v[1],v[2][-1]))
    for a in sorted(arr)[:9]:
        print(a,'recheck across q',[(q,tuple(trial(.7507,q,*a[1:3])[:2])) for q in (.8,.83,.86,.89,.92)],flush=True)
