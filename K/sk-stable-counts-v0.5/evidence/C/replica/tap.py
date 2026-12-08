"""[수치만] Direct zero-temperature two-group TAP 1RSB saddle (DCL v2 Appendix F/H)."""
import sys
sys.dont_write_bytecode=True
import numpy as np
from scipy.special import roots_legendre,roots_hermitenorm,logsumexp,log_ndtr
from scipy.optimize import least_squares
from functools import lru_cache
from math import sqrt,pi
from pathlib import Path
ROOT=Path(__file__).absolute().parent
@lru_cache(None)
def quad(level):
    g,h=roots_legendre(level)
    cuts=[0,.05,.1,.2,.4,.8,1.4,2,3,4,5,7,9,12,16,21]
    A=[];W=[]
    for c,d in zip(cuts,cuts[1:]):
        a=(c+d)/2+(d-c)/2*g
        A.extend(a);W.extend((d-c)/2*h*2/np.sqrt(2*pi)*np.exp(-a*a/2))
    b,bw=roots_hermitenorm(max(6,level))
    a=np.array(A)[:,None];wt=np.array(W)[:,None]*bw[None,:]/sqrt(2*pi)
    return a,b[None,:],wt/np.sum(wt)
def evals(x,y,level=8,allvals=False):
    q,ka,ka1,ss,m=x;dd=1-q
    a,b,W=quad(level)
    w=np.sqrt(q)*a;v=ka1/np.sqrt(q)*a+np.sqrt(ss)*b
    wc=ss+ka1*ka1/q
    t=y+(ka-ka1)/dd
    up=(dd*t+w)/np.sqrt(dd); un=(dd*t-w)/np.sqrt(dd)
    cp=log_ndtr(up);cn=log_ndtr(un)
    lp=.5*dd*t*t+y*w+v+cp;ln=.5*dd*t*t-y*w-v+cn
    logz=np.logaddexp(lp,ln)
    pp=np.exp(lp-logz);pn=np.exp(ln-logz)
    sg=pp-pn
    hpos=np.sqrt(dd)*(up+np.exp(-.5*up*up-np.log(2*pi)/2-cp))
    hneg=np.sqrt(dd)*(un+np.exp(-.5*un*un-np.log(2*pi)/2-cn))
    ah=pp*hpos+pn*hneg
    hm=pp*hpos-pn*hneg
    D=hm-w-(ka-ka1)*sg
    mean0=np.sum(W*logz)
    shift=logz-mean0
    u=m*shift
    av=np.sum(W*np.expm1(u))
    dl=np.log1p(av)
    def centered_exp(z):
        # (z-1) exp(z)+1 through degree 7 near zero
        poly=.5+z*(1/3+z*(1/8+z*(1/30+z*(1/144+z/840))))
        return np.where(abs(z)<.025,z*z*poly,(z-1)*np.exp(z)+1)
    if abs(av)<.02:
        off=-av*av*(.5+av*(-1/6+av*(1/12+av*(-1/20+av/30))))
    else:
        off=av-(1+av)*dl
    tilted_kl=(np.sum(W*centered_exp(u))+off)/((1+av)*m*m)
    phi=mean0+dl/m
    wt=W*np.exp(m*shift-dl)
    E=lambda X:np.sum(wt*X)
    hbar=E(ah)
    K=ka1**2+q*wc+2*y*q*ka1+y*y*q*q/2
    # The last residual is divided by m to maintain scale near a small breakpoint.
    res=np.array([(E(sg*sg)-q)/q,
                  (E(ah-w*sg)-ka+ka1)/dd-y-ka,
                  (E(D*sg)/dd-y*q-ka1),
                  (E(D*D)/dd**2-2*y*ka1-y*y*q-wc),
                  (tilted_kl-K/2)])
    if not allvals:return res
    depth=-(ka-hbar+.5*y-(1-m)*(q*ka1+y*q*q/2))
    sigma=-(ka**2)/2-(ka-ka1)**2/(2*dd)-wc/2-y*hbar+y*y/4+(1-m)/2*(ka1**2+q*wc-y*y*q*q/2)+phi
    return res,depth,sigma
def solve(y,init,level=8,budget=200):
    if y<=.9 and init[0]<.18:
        # Finite scaled coordinates through the small-overlap bifurcation.
        q0,ka,ka1,ss,m=init
        start=[q0,ka,ka1/q0,ss/q0**2.5,m/q0]
        def physical(a):
            q,k,l,c,t=a
            return np.array([q,k,q*l,c*q**2.5,q*t])
        def f(a):
            q=a[0]
            return evals(physical(a),y,level)/np.array([1.,1.,q,q,q*q])
        lo=np.array([1e-7,-1.,-.8,0.,.0001])
        hi=np.array([.3,1.5,.8,.15,3.])
        rs=least_squares(f,np.clip(start,lo+1e-14,hi-1e-14),bounds=(lo,hi),xtol=3e-14,ftol=3e-14,gtol=3e-14,max_nfev=budget,x_scale='jac',jac='3-point')
        x=physical(rs.x)
        rr,e,s=evals(x,y,level,True)
        return x,float(np.max(np.abs(rr))),float(e),float(s),rs.nfev
    lower=[1e-6,-1.,-.6,1e-15,.001];upper=[.995,1.5,.6,.3,3.0]
    f=lambda x:evals(x,y,level)
    rs=least_squares(f,np.clip(init,np.array(lower)+1e-12,np.array(upper)-1e-12),bounds=(lower,upper),
                     xtol=3e-14,ftol=3e-14,gtol=3e-14,max_nfev=budget,x_scale='jac')
    rr,e,s=evals(rs.x,y,level,True)
    return rs.x,float(np.max(np.abs(rr))),float(e),float(s),rs.nfev
if __name__=='__main__':
    y=4.01330096717
    for ka in [.03,.1,.3]:
        for m in [.12,.35,.65]:
            x,r,e,s,n=solve(y,[.875,ka,-.01,.00005,m])
            print(y,ka,m,x,r,e,s,n,flush=True)
