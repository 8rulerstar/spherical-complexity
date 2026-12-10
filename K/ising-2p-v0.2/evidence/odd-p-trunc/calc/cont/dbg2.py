import numpy as np, ct3, time
from ct3 import *
q,e=0.025,0.68131
tid=make_tilt(q,e); T=TILTS[tid]
t0,mu0,v,nrm=trial(q,e,T,T['v'])
from cf3_helpers import tau_of_e
TR=np.zeros((1,9)); TR[0,:4]=t0; TR[0,4:8]=mu0; TR[0,8]=tau_of_e(e)
for w in (0.0,1e-6,1e-5,1e-4,1e-3):
    B=np.array([[q-w,q+w,e-w/10,e+w/10]])
    t=time.time(); print(w,evalboxes(B,[tid],TR),time.time()-t)
