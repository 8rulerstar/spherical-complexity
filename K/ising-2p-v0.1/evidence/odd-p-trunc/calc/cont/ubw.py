# Centre-enclosure width of ct3.UB near E_t (why ct3 boxes stall, CERT-CONT-MB.md 3). usage: python ubw.py
import os,sys
sys.path.insert(0,__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../..'))+'/odd-p-trunc/calc/cont')
import numpy as np, ct3, ctK, joint, pair, iv
from ct3 import TILTS, model, IV, TM2
from cf3_helpers import tau_of_e
Et=0.6813437317601854; c,p=0.9,3
for (q,e) in [(0.0011,Et-1e-6),(0.002,Et-1e-6),(0.005,Et-1e-6),(0.0011,Et-2e-5)]:
    tid=ctK.make_tilt(q,e); T=TILTS[tid]
    t0,mu0,v,nrm=ct3.trial(q,e,T,T['v'])
    Pl,_,_,_=joint.Psi_tilt(q,e,c,p,T['a'],T['beta'],T['gam'],T['tau'],T['v'].copy())
    upf=Pl-T['c0']; S2=2*pair.Sigma(e,c,p)
    P=dict(a=np.array([T['a']]),beta=np.array([T['beta']]),gam=np.array([T['gam']]),tau=np.array([T['tau']]),c0=np.array([T['c0']]),t0=np.array([t0]),mu0=np.array([mu0]))
    h=np.array([1e-12])
    Q=TM2.var(0,np.array([q]),None,h,h); E=TM2.var(1,np.array([e]),None,h,h)
    U,ok=ct3.UB(Q,E,P); Sl=model.sigma_lower(E,np.array([tau_of_e(e)]))
    print(f"q={q} e=Et-{Et-e:.0e}: float up-2S={upf-S2:+.4e}  UB-upf={U.c[0].lo[0]-upf:+.3e}  2Sl-2S={2*Sl.c[0].lo[0]-S2:+.3e} ok={ok}",flush=True)
    B=np.array([[q-1e-9,q+1e-9,e-1e-11,e+1e-11]]); TR=np.zeros((1,9)); TR[0,:4]=t0; TR[0,4:8]=mu0; TR[0,8]=tau_of_e(e)
    lb,AQ,AE,MC,RW=ct3.evalboxes(B,[tid],TR)
    print(f"   evalboxes Mc={MC[0]:+.4e}; 2Sl-U-eps={2*Sl.c[0].lo[0]-U.c[0].hi[0]-T['eps']:+.4e}; U.c0=[{U.c[0].lo[0]!r},{U.c[0].hi[0]!r}] upf={upf!r} S2={S2!r}",flush=True)
