"""Continue the quartic and six-moment gated laws in depth under strictly negative central curvature."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from higher import evaluate as E6
sys.path.insert(0,str(Path(__file__).absolute().parent.parent/'deep-lower'))
from rayleigh import evaluate as E4
from hinges import evaluate as E8
mode=sys.argv[1];f=E8 if mode=='eight' else (E6 if mode=='six' else E4)
par=np.array([.010,.5449,.055,-.030,.0014,.0083,-.00082,0.,0.,0.,0.])
ds=np.array([.025,.01,.01,.003,.008,.002,.0003,.09,.10,.08,.08])
if mode=='four':par=par[:5];ds=ds[:5]
z=np.zeros(len(par));pmin=np.array([.002,.46,-.005,-.09,.00125,-.025,-.004,-.55,-.55,-.55,-.55])[:len(par)];pmax=np.array([.16,.64,.14,-.002,.10,.025,.004,.55,.55,.55,.55])[:len(par)]
bounds=list(zip((pmin-par)/ds,(pmax-par)/ds))
qs=np.array([.31,.53,.64,.70,.735,.765,.81,.855,.895,.925,.95,.97,.982])
for e in (.758,.75825):
    cache={}
    def get(z):
        key=tuple(z)
        if key in cache:return cache[key]
        p=par+ds*z;b,v,c3,c4,ep=p[:5]
        a=1-v/(2-2*e)-ep
        try:
            ex={} if mode=='four' else {'shape5':p[5],'shape6':p[6],'shape_hinges':p[7:]}
            J,r=f(e,b,v,c3,c4,a,qs,**ex)
            R=np.array([rr[0] for rr in r])
            if not all(np.isfinite(R)):raise ValueError()
            val=(J*100,-100*(R+2e-5))
        except (ValueError,AssertionError):val=(-10,np.zeros(len(qs))-1)
        cache[key]=val;return val
    ans=minimize(lambda z:-get(z)[0],z,jac=None,method='SLSQP',bounds=bounds,constraints=({'type':'ineq','fun':lambda z:get(z)[1]},),options={'maxiter':75,'ftol':2e-8,'eps':2e-5})
    z=ans.x;p=par+ds*z;a=1-p[1]/(2-2*e)-p[4]
    print(mode,e,len(cache),ans.success,repr(list(p)),a,'scaled J,slacks',get(z),flush=True)
