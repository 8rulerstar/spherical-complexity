"""Stationary joint row and cross-spectral optimization; floating scan."""
from pathlib import Path
import sys
from functools import lru_cache
import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp
import profile as sp
# Load the row trial by file path to avoid the unrelated module name profile.
import importlib.util
rowfile=Path(__file__).resolve().parents[1]/'deep-lower/profile.py'
spec=importlib.util.spec_from_file_location('one_row_profile',rowfile)
rr=importlib.util.module_from_spec(spec);spec.loader.exec_module(rr)

def evaluate(e,b,v,k3,k4,a,t,qs,n=800,rows='leg'):
    m=2*e;x,lw,poly=rr.grid(b,e,rows);u=(x-m)/np.sqrt(v)
    frm=lw-(x-e)**2/2+k3*poly[2]+k4*poly[3]
    def one(vv):
        z=frm+vv@poly[:2]
        return poly@np.exp(z-logsumexp(z))
    onefit=root(lambda vv:one(vv)[:2]-[0,v/.49],[.25,-.13])
    coef=np.r_[onefit.x,k3,k4];num=lw-(x-e)**2/2+coef@poly
    logZ=logsumexp(num);lp=num-logZ
    tar=poly@np.exp(lp)
    J=np.log(2)-e*e/2+logZ-coef@tar-a*a/4-(t-1-np.log(t))/2
    p=(poly-tar[:,None])
    xw=(u[:,None]+u[np.newaxis,:])/2
    yw=u[:,None]*u[np.newaxis,:]
    logref=lp[:,None]+lp[np.newaxis,:]
    _,w,g,B=sp.measure(m,v,a,t,n)
    assert abs(w@g-1)<.001,('insufficient resolution',w@g)
    xx=np.array([1.,-1.])
    def field(q,A,C):
        Q=1-q*q;fr=(1+xx*q)/2
        return (-fr@np.log(fr)-np.log(2)-.5*np.log(Q)+
                (-v*q*q+m*np.sqrt(v)*q*A+v*q*C)/Q+v*(1+q*q)*A*A/(2*Q*Q)+sp.stats(q,A,C,m,v))
    prev=None;out=[]
    for q in qs:
        fs=(1+xx*q)/2
        def terms(par,ret=False):
            lam=par[:4];c=par[4:7];sa=par[7];C=par[8];A=sa*(1-q)
            # cap bad iterates outside Gram feasibility by evaluating logs on complex values.
            h=1e-18
            F=field(q,A,C)
            if not np.isfinite(F):return np.full(9,1e4)
            ga=field(q,A+1j*h,C).imag/h-c[1]
            gc=field(q,A,C+1j*h).imag/h-c[2]
            pl=lam@p
            unsigned=logref+pl[:,None]+pl[None,:]
            signed=ga*xw+gc*yw
            es=[];ls=[];aa=[];cc=[]
            for s in xx:
                k=unsigned+s*signed
                norm=logsumexp(k);den=np.exp(k-norm)
                es.append(p@den.sum(axis=0));aa.append(s*np.sum(den*xw));cc.append(s*np.sum(den*yw));ls.append(norm)
            dis,dv,_=sp.dual(c,B,w)
            if ret:return F+dis-c@np.array([q,A,C])+fs@ls-ga*A-gc*C
            return np.r_[fs@np.array(es),dv-[q,A,C],(fs@aa-A)/(1-q),fs@cc-C]
        init=np.r_[np.zeros(7),.65*q*(1+q),.5*q]
        fits=[]
        for start in ([prev,init] if prev is not None else [init]):
            fit=root(terms,start,tol=4e-9)
            if np.max(np.abs(terms(fit.x)))<4e-7:
                fits.append(fit);break
        if not fits:
            out.append((q,np.nan));continue
        prev=fits[0].x
        out.append((q,terms(prev,True)))
    return J,out
if __name__=='__main__':
    import warnings
    warnings.filterwarnings('ignore',category=RuntimeWarning)
    qs=np.round(np.arange(.02,.971,.025),6)
    for e in [.758,.759,.76]:
        for b,v,k3,k4,a,t in [(.047,.549,.0845,-.01466,-.14,1.),(.046,.550,.0845,-.01466,-.122,.975),(.044,.555,.082,-.014,-.124,.96),(.044,.553,.078,-.0134,-.134,.966)]:
            if ((2-2*e)*(2-a-t)-v)<0:continue
            z,res=evaluate(e,b,v,k3,k4,a,t,qs,900)
            print(e,b,v,k3,k4,a,t,'J',z,'max',max((ex,q) for q,ex in res if np.isfinite(ex)),'valid',sum(np.isfinite(ex) for q,ex in res),'of',len(qs),flush=True)
            print(' '.join(f'{q}:{ex:.6f}' for q,ex in res[::3]),flush=True)
