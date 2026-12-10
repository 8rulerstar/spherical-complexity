import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
PKG='<evidence>/odd-p-trunc/calc/cont'
sys.path.insert(0,PKG)
import m3, numpy as np, pair, joint
from m3 import model
from iv import IV
c,p=0.9,3
for tau_ in (0.0,0.8,1.18):
  for A0 in (0.3,0.7281):
    d=model.tau_quantities(IV(np.array([tau_])))
    e=float(d['e'].mid()[0]); yb=float(d['ybar'].mid()[0]); D=float(d['D'].mid()[0]); kap=float(d['kappa'].mid()[0]); Sig=float(d['Sig'].mid()[0])
    k0=2-yb; B=kap-A0**2/k0
    P00,v00,_=pair.Psi(0.0,e,c,p)
    vals=[]
    hs=np.array([0.004,0.008,0.012,0.016,0.02])
    for q in hs:
        u=A0*q; fp=u*u/(2*(1+u)); t=u*u/k0**2; b=fp/k0; g=-fp*(1+u)/k0+2*t*k0; c0=u**3/6-u**4/8-u*u
        P0,v0,_=pair.Psi(q,e,c,p,v0=v00)
        Pl,vl,nrm,_=joint.Psi_tilt(q,e,c,p,np.array([1.0,0.0]),b,g,t,v0.copy())
        vals.append(Pl-c0-2*Sig)
    vals=np.array(vals)
    co=np.polyfit(hs,vals,4)[::-1]
    print(f"tau={tau_} A0={A0} e={e:.5f} D={D:+.5f} |Psi(0)-2Sig|={abs(P00-2*Sig):.1e} fit a0={co[0]:+.2e} a1={co[1]:+.2e} a2={co[2]:+.6f} analytic 1/2DB={0.5*D*B:+.6f} (1/2 kappa D={0.5*kap*D:+.6f})",flush=True)
