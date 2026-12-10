# Development check (not part of the certificate): modelc with c as point interval vs certify-even/model.py at c=0.9.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__)); CE=os.path.join(HERE,'../../certify-even/calc')
sys.path.insert(0,HERE)
import numpy as np, iv, modelc
from iv import IV
from jet import Jet
import importlib.util
spec=importlib.util.spec_from_file_location('model_ce',os.path.join(CE,'model.py')); mce=importlib.util.module_from_spec(spec); spec.loader.exec_module(mce)
modelc.set_c(iv.const('0.9'))
T=IV(np.array([0.3,1.0]),np.array([0.30001,1.00001]))
a=modelc.tau_quantities(T); b=mce.tau_quantities(T)
for k in ('e','Sig','D','kappa'): print(k,a[k].lo,b[k].lo,a[k].hi-a[k].lo)
Q=Jet.var(0,IV(0.5),2,2); E=Jet.var(1,IV(0.6),2,2)
z=[IV(0.3)]*4; mu=[IV(-0.4)]*4
print(modelc.pair_upper(Q,E,z,mu).c[0], mce.pair_upper(Q,E,z,mu).c[0])
# chord sigma vs exact at tau=0.6
t=np.array([0.6]); d=modelc.tau_quantities(IV(t))
E=IV(d['e'].mid()); print('Sig',d['Sig'].lo, modelc.sigma_lower_chord(E,d['kq'].mid(),t-1e-4,t+1e-4).lo)
