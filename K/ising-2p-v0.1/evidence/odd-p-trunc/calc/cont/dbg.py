import numpy as np, ct3, time
from ct3 import *
q,e=0.025,0.68131
t=time.time(); tid=make_tilt(q,e); T=TILTS[tid]; print("tilt",time.time()-t,{k:T[k] for k in ('beta','gam','tau','c0','eps','dual')})
t0,mu0,v,nrm=trial(q,e,T,T['v']); print("nrm",nrm)
from cf3_helpers import tau_of_e
TR=np.zeros((1,9)); TR[0,:4]=t0; TR[0,4:8]=mu0; TR[0,8]=tau_of_e(e)
for w in (0.0,1e-6,1e-4):
    B=np.array([[q-w,q+w,e-w/10,e+w/10]])
    P=dict(a=T['a'][None,:],beta=np.array([T['beta']]),gam=np.array([T['gam']]),tau=np.array([T['tau']]),c0=np.array([T['c0']]),t0=TR[:,:4],mu0=TR[:,4:8])
    Q=Jet.var(0,IV(B[:,0],B[:,1]),2,2); E=Jet.var(1,IV(B[:,2],B[:,3]),2,2)
    t=time.time(); U,ok=UB(Q,E,P); print("UB time",time.time()-t, "ok",ok, "U0",U.c[0], [x for x in U.c[1:]])
    S=2.0*model.sigma_lower(E,TR[:,8]); print("2S",S.c[0])
    print(evalboxes(B,[tid],TR))
r=joint.bound(q,e,c,p); print("float up",r['up'],"Psi",r['Psi'],"2S",2*pair.Sigma(e,c,p))
