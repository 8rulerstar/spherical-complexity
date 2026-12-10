# Independent float check of NOTES.md 8.1-8.2: q^0,q^1,q^2 coefficients of M(q)=Psi^{l_q}(q;e)-2Sigma(e),
# l_q with k0=2-ybar(e) (or a given constant k0), u=A0 q, constant term u^3/6-u^4/8 (as kTM.py).
# Also (H5): k*(0), m*(0) by finite differences of Psi^l in gam, beta at q=0 (envelope), a=e_+=(1,0).
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
PKG='<evidence>/odd-p-trunc/calc/cont'
sys.path.insert(0,PKG)
import m3, numpy as np
from m3 import model
from iv import IV
import joint, pair
from cf3_helpers import tau_of_e
c,p=0.9,3
a=np.array([1.0,0.0])
def tq(e):
    d=model.tau_quantities(IV(np.array([tau_of_e(e)])))
    return {k:0.5*(v.lo[0]+v.hi[0]) for k,v in d.items()}
def M(q,e,A0,k0,S2):
    P0,v0,_=pair.Psi(q,e,c,p)
    u=A0*q; fpv=u*u/(2*(1+u)); tau=u*u/k0**2; beta=fpv/k0; gam=-fpv*(1+u)/k0+2*tau*k0; c0=u**3/6-u**4/8-u*u
    Pl,vl,nrm,_=joint.Psi_tilt(q,e,c,p,a,beta,gam,tau,v0.copy())
    return Pl-c0-S2,nrm
def fit(e,A0,k0mode,h):
    Q=tq(e); S2=2*pair.Sigma(e,c,p); d=-Q['D']; kap=Q['kappa']; Vy=Q['Vy']; yb=Q['ybar']
    k0=2-yb if k0mode is None else k0mode
    js=np.arange(1,6); qs=h*js
    Mp=np.array([M(q,e,A0,k0,S2)[0] for q in qs]); Mm=np.array([M(-q,e,A0,k0,S2)[0] for q in qs])
    Ev=(Mp+Mm)/2; Od=(Mp-Mm)/2
    Ve=np.vander(qs,10,increasing=True)[:,0::2]; Vo=np.vander(qs,10,increasing=True)[:,1::2]
    ce=np.linalg.solve(Ve,Ev); co=np.linalg.solve(Vo,Od)
    M0,_=M(0.0,e,A0,k0,S2)
    pred=-0.5*d*(kap-A0**2/(2-yb))                  # NOTES 8.2 (k0=2-ybar)
    predg=0.5*kap*(-d)-(A0**2/2)*(Vy-(Vy+d))/k0+(A0/k0)**2*(Vy+d-k0)**2   # general k0, with k*=Vy+d, m*=Vy
    print(f"e={e:.10f} d={d:+.4e} A0={A0} k0={'2-ybar' if k0mode is None else k0mode} h={h}: M(0)={M0:+.2e} c0fit={ce[0]:+.2e} c1fit={co[0]:+.2e} "
          f"c2fit={ce[1]:+.8e} pred={pred:+.8e} predGen={predg:+.8e} rel={(ce[1]-predg)/abs(predg):+.2e} c3fit={co[1]:+.6f}",flush=True)
def h5(e,q=0.0,db=1e-5):
    Q=tq(e); P0,v0,_=pair.Psi(q,e,c,p)
    def T(beta,gam): return joint.Psi_tilt(q,e,c,p,a,beta,gam,0.0,v0.copy())[0]
    kstar=-(T(0,db)-T(0,-db))/(2*db); mstar=-(T(db,0)-T(-db,0))/(2*db)
    print(f"H5 e={e:.8f} q={q}: k*={kstar:.9f} 2-ybar={2-Q['ybar']:.9f}  m*={mstar:.9f} Vy={Q['Vy']:.9f}",flush=True)
if __name__=="__main__":
    Et=0.6813437317601854
    for e in (0.66,0.675,0.6805,Et-2e-5): h5(e)
    for e in (0.66,0.675,0.6805,0.68132,Et-2e-5,Et-3e-6):
        for A0 in (0.7281,1.3):
            fit(e,A0,None,4e-3)
    fit(0.675,0.7281,None,2e-3)
    fit(0.675,0.7281,0.728126,4e-3)     # constant k0: the extra (A0/k0)^2(k*-k0)^2 term must appear
    fit(0.66,1.3,0.728126,4e-3)
