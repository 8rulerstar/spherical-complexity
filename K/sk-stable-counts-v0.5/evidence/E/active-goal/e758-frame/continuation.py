"""Continue the certified energy-.758 shape family, keeping the product curvature strictly negative."""
from shape_scout import *
from functools import lru_cache
from sys import argv
depth=float(argv[1]);full.e=depth;full.m=2*depth
def start(z,n,depth):
    b,v,c3,c4,c5,c6,a,k=z;t=2-v/(2-2*depth)-a-k
    gl,wt=roots_legendre(n);x=b+(1+gl)*(5.2504-b)/2;T=(x-2*depth)/.7;F=np.vstack([T**i for i in range(1,7)])
    h=np.log(wt*(5.2504-b)/2/np.sqrt(2*np.pi))-(x-depth)**2/2+z[2:6]@F[2:]
    def eq(c):
        h0=h+c@F[:2];return F[:2]@np.exp(h0-logsumexp(h0))-[0,v/.49]
    c=root(eq,[.25,-.12]).x
    if np.max(abs(eq(c)))>1e-6:raise ValueError()
    lp=h+c@F[:2];p=np.exp(lp-logsumexp(lp))
    j=np.log(2)-depth**2/2+logsumexp(lp)-np.r_[c,z[2:6]]@(F@p)-a*a/4-(t-1-np.log(t))/2
    full.a=a;full.t=t;full.v=v;full.r=np.sqrt(v);full.law=lambda n,binned=False:(p,(x-full.m)/full.r)
    return j,t,c
seed=np.loadtxt(P/'shape-safe.txt')
ds=np.array([.012,.005,.006,.0025,.001,.00010,.004,.0006])
qs=np.array([.35,.48,.61,.66,.70,.735,.775,.82,.86,.89,.92,.94,.955,.967,.977,.984])
n=50
lo=np.array([.002,.520,.03,-.06,-.005,-.0018,-.14,.0007]);hi=np.array([.050,.59,.14,-.002,.017,.00045,-.073,.012])
@lru_cache(None)
def calc(tup):
    z=seed+ds*np.array(tup)
    try:
        j,t,c=start(z,n,depth)
        ex=np.array([full.fit(q,at(q),n)[0] for q in qs])
    except (ValueError,AssertionError,np.linalg.LinAlgError):return (-1,-np.ones(len(qs)))
    return j*100,-100*(ex+np.minimum(.00004,.00013*qs**2))
def cb(t):
    j,s=calc(tuple(t));p=seed+ds*t
    if min(s)>-5e-7:
        np.savetxt(P/f'continuation-{depth}.txt',p)
        print('feasible',j,min(s),p,flush=True)
if len(argv)>2 and argv[2]=='verify':
    z=np.loadtxt(P/f'continuation-{depth}.txt');qgrid=np.r_[.01,.03,.06,.1,.2,.3,.4,np.arange(.5,.9,.01),np.arange(.9,.992,.0025)]
    for N in [72,100]:
        j,t,c=start(z,N,depth);ans=[];st=None;prev=None
        for q in qgrid:
            starts=[at(q)] if st is None else [st,at(q)]
            if prev is not None:starts.insert(0,st+(q-q0)/(q0-q1)*(st-prev))
            for x in starts:
                try:
                    row=full.fit(q,x,N)
                    if st is not None:q1=q0
                    prev,st,q0=st,np.array(row[1:3]),q
                    ans.append(row[0]);break
                except Exception:continue
            else:ans.append(np.nan)
        ans=np.array(ans);i=np.nanargmax(np.where(qgrid>.3,ans,np.nan));print('verify',N,j,t,c,qgrid[i],ans[i],'central',ans[0], 'missing',qgrid[np.isnan(ans)],flush=True)
else:
    r=minimize(lambda t:-calc(tuple(t))[0],np.zeros(8),method='SLSQP',bounds=list(zip((lo-seed)/ds,(hi-seed)/ds)),constraints=({'type':'ineq','fun':lambda t:calc(tuple(t))[1]},),callback=cb,options={'eps':2e-5,'maxiter':65,'ftol':3e-8})
    print('end',r.success,r.message,calc(tuple(r.x)),flush=True);cb(r.x)
