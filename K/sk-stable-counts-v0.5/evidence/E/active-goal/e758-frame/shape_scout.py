"""Exploratory continuation of the one-site shape at .758 using full-marginal row balancing."""
import sys, warnings
from pathlib import Path
import numpy as np
from scipy.optimize import root,minimize
from scipy.special import logsumexp,roots_legendre
from functools import lru_cache
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'e758-middle'))
import full
warnings.filterwarnings('ignore',category=RuntimeWarning)
sg=np.loadtxt(P.parent/'e758-middle'/'scout.log',usecols=(3,6,7));sg=sg[np.isfinite(sg).all(axis=1)]
def at(q):return sg[np.argmin(abs(sg[:,0]-q)),1:]
refs=np.array([.0054,.544702,.0555771,-.033772,.00923232,-.000894866,-.122,.00050])
ds=np.array([.015,.003,.005,.002,.001,.00008,.002,.0004])
def init(params,n):
    b,v,c3,c4,c5,c6,a,margin=params
    e=.758;m=2*e;t=2-v/(2-m)-a-margin
    gl,wt=roots_legendre(n);x=b+(1+gl)*(5.2504-b)/2;T=(x-m)/.7;f=np.vstack([T**j for j in range(1,7)])
    h=np.log(wt*(5.2504-b)/2/np.sqrt(2*np.pi))-(x-e)**2/2+params[2:6]@f[2:]
    target=[0,v/.49]
    def g(z):ll=h+z@f[:2];return f[:2]@np.exp(ll-logsumexp(ll))-target
    z=root(g,[.2628,-.066],tol=1e-10).x;ll=h+z@f[:2];p=np.exp(ll-logsumexp(ll));assert max(abs(g(z)))<2e-8
    J=np.log(2)-e*e/2+logsumexp(ll)-np.r_[z,params[2:6]]@(f@p)-a*a/4-(t-1-np.log(t))/2
    full.v=v;full.r=np.sqrt(v);full.a=a;full.t=t;full.law=lambda n,binned=False:(p,(x-m)/np.sqrt(v))
    return J,t,z
def branch(params,qs,n):
    j,t,z=init(params,n)
    vals=[]
    for q in qs:
        try:y=full.fit(q,at(q),n)[0]
        except Exception:return -1,t,z,np.repeat(1,len(qs))
        vals.append(y)
    return j,t,z,np.array(vals)
if __name__=='__main__':
    mode=sys.argv[1];g1=[.48,.57,.64,.68,.715,.76,.84,.92,.956,.971,.981];n=48
    if mode=='check':
        p=np.loadtxt(P/'shape-candidate.txt');qs=np.r_[.01,.025,.05,.1,.2,.3,.4,.5,np.arange(.53,.93,.01),np.arange(.935,.988,.003)]
        for n in [67,96]:
            j,t,z,val=branch(p,qs,n);print('refinement',n,'J',j,t,'l,k2',z,'top',qs[np.argmax(val)],max(val),'max mid',max(val[qs>.4]),flush=True)
        sys.exit(0)
    basis=np.zeros(8);lo=np.array([.002,.535,.03,-.056,.004,-.0016,-.132,.00024]);hi=np.array([.036,.56,.085,-.015,.013,-.0004,-.098,.004])
    @lru_cache(None)
    def assess(zz):
        z=np.array(zz);p=refs+ds*z
        j,t,c,r=branch(p,g1,n)
        return j*100,-100*(r+np.array([.000010]*(len(g1))))
    def cb(z): 
        p=refs+z*ds;j,sl=assess(tuple(z))
        if sl.min()>-1e-7:
            print('feasible',j,sl.min(),p,flush=True)
            np.savetxt(P/'shape-candidate.txt',p,fmt='%.14g')
    rs=minimize(lambda z:-assess(tuple(z))[0],basis,method='SLSQP',bounds=list(zip((lo-refs)/ds,(hi-refs)/ds)),constraints=({'type':'ineq','fun':lambda z:assess(tuple(z))[1]},),callback=cb,options={'eps':2e-5,'ftol':1e-8,'maxiter':65})
    p=refs+ds*rs.x;print(rs.success,rs.message,p,assess(tuple(rs.x)),flush=True);cb(rs.x)
