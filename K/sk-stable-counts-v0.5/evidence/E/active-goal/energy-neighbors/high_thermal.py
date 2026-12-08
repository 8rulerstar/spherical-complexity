"""Select fixed finite-temperature trials for the high-energy Gibbs entropy comparison."""
import csv,sys,math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
here=Path(__file__).absolute().parent
sys.path.insert(0,str(here.parent/'ground-lower'))
from thermal_opt import trial
with (here.parent/'ground-ceiling/trial-16.csv').open() as fp:
    table=list(csv.DictReader(fp))
knots=np.array([float(r['q_right']) for r in table])
gam=np.array([float(r['gamma']) for r in table])
def structure(par):
    beta,c,scale,eta=par
    qea=1-c/beta**2
    keep=knots<qea-.00001
    qs=np.r_[knots[keep],qea]
    cs=gam[:len(qs)]*scale*(1+eta*(1-qs))
    # Start final plateau before gamma crosses the physical limit.
    ok=cs<beta
    qs,cs=qs[ok],cs[ok]
    return beta,qs,cs
def unit(par,e,prec=65):
    beta,qs,cs=structure(par)
    if not len(qs) or len(qs)<4 or not np.all(np.diff(cs)>=0):return 100.
    return trial(np.r_[beta,qs,cs],e,prec,.014,len(qs))
if __name__=='__main__':
 e=.763
 res=minimize(unit,[14.5,1.55,1.,0.],args=(e,),method='Nelder-Mead',
              options=dict(maxiter=170,xatol=.0004,fatol=2e-9))
 print('parameters',res.x,'value',unit(res.x,e,145),flush=True)
 beta,qs,cs=structure(res.x)
 with (here/'high-thermal-trial.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['beta','right','gamma'])
    for q,c in zip(qs,cs):w.writerow([f'{beta:.9f}',f'{q:.12f}',f'{c:.12f}'])
