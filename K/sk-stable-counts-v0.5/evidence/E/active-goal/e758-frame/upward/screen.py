from pathlib import Path
import numpy as np,sys,warnings
from concurrent.futures import ProcessPoolExecutor
P=Path(__file__).parent;sys.path.insert(0,str(P.parent))
import shape_scout as start
import full
from scipy.optimize import root
warnings.filterwarnings('ignore',category=RuntimeWarning)
p=np.loadtxt(P.parent/'shape-robust.txt')
cached=np.loadtxt(P.parent/'shape-robust-96.txt');cached=cached[np.isfinite(cached[:,1])]
def solve(par):
    e,n=par;J,t,co=start.init(p,n);full.e=e;full.m=2*e
    qs=np.r_[.006,.02,.05,.1,.20,.32,.44,.50,np.arange(.55,.87,.005),np.arange(.875,.986,.0025),.988,.990]
    out=[]
    for q in qs:
        idx=np.argmin(abs(cached[:,0]-q));ac=cached[idx,2:4]
        try: out.append([q,*full.fit(q,ac,n)[:5]])
        except Exception:out.append([q,*([np.nan]*5)])
    z=np.array(out);np.savetxt(P/f'full-{e}-{n}.txt',z)
    def best(lo,hi):
        sl=z[(z[:,0]>lo)&(z[:,0]<hi)];k=np.nanargmax(sl[:,1]);return sl[k,:2]
    print(e,n,'J',J+.758**2-e**2,'best below .8, above .8',best(.3,.8),best(.8,1),'missing',list(z[np.isnan(z[:,1]),0]),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex:list(ex.map(solve,[(e,n) for e in [.758025,.75805,.758075,.75810,.758125,.75815,.7582,.7583,.7585] for n in (67,96)]))
