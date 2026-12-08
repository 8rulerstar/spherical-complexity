"""Full continuous row-marginal stationary samples with free Rayleigh and norm targets."""
from pathlib import Path
import sys,os,warnings
from concurrent.futures import ProcessPoolExecutor
P=Path(__file__).parent
sys.path.insert(0,str(P.parent/'e758-middle'))
import full
import numpy as np
warnings.filterwarnings('ignore',category=RuntimeWarning)
qs=np.r_[.012,.025,.05,.1,.2,.3,.4,.5,.55,.60,np.arange(.63,.9001,.015),np.arange(.91,.9901,.005),.992,.994,.9952]
s=np.loadtxt(P.parent/'e758-middle'/'scout.log',usecols=(3,6,7))
s=s[np.isfinite(s).all(axis=1)]
def calc(param):
    a,t,n=param;full.a=a;full.t=t
    J=.00137536328+(.125739**2-a*a)/4-(t-1-np.log(t))/2
    out=[]
    for q in qs:
        i=np.abs(q-s[:,0]).argmin()
        try:
            z=full.fit(q,s[i,1:],n,False)
            out.append((q,*z[:3]))
        except (ValueError,AssertionError,np.linalg.LinAlgError):
            out.append((q,np.nan,np.nan,np.nan))
    table=np.array(out);np.savetxt(P/f'branch-{a}-{t}-{n}.txt',table,fmt='%.14g')
    low=table[table[:,0]<.4];mid=table[(table[:,0]>=.4)&(table[:,0]<=.85)];high=table[table[:,0]>.85]
    def best(M):
        i=np.nanargmax(M[:,1]);return M[i,:2]
    print(a,t,n,'J',J,'best low/mid/high',best(low),best(mid),best(high),'missing',sum(np.isnan(table[:,1])),flush=True)
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 67
    if n<90:
        jobs=[(a,t,n) for a in (-.116,-.118,-.12,-.122,-.124) for t in (.975,.98,.985,.99,1.,1.01)]
    else:jobs=[(-.12,.99,n),(-.12,.98,n),(-.118,.985,n),(-.12,1.,n)]
    with ProcessPoolExecutor(4) as pool:list(pool.map(calc,jobs))
