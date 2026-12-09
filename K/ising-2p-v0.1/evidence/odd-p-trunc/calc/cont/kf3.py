# Corner K design probe [float only], (c,p)=(0.9,3): q<0.001, e near E_t.
# Compares, at the plug-in point, the C-NEAR-1-v3 4.2 minorant (tau=u*^2/k*^2, eps=0 proven for u*<=0.15)
# with ct3's adaptive-tau minorant, and tests the fixed-slope choice u_c = A q (tangent not at the actual u),
# which a q-Taylor model with e-box constants would use.  Prints (bound-2Sigma)/q^3 and the constants kappa, Vy, slope.
# usage: python kf3.py
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import m3, numpy as np, iv
from m3 import model
from iv import IV
import joint, pair
from cf3_helpers import tau_of_e
from scipy.optimize import brentq
c,p=0.9,3
def log(*a): print(*a,flush=True)
f=joint.f; fp=joint.fp
def tq(e):
    d=model.tau_quantities(IV(np.array([tau_of_e(e)])))
    return {k:0.5*(v.lo[0]+v.hi[0]) for k,v in d.items()}
# E_t from the tau where D=0
def Dt(t):
    d=model.tau_quantities(IV(np.array([t]))); return 0.5*(d['D'].lo[0]+d['D'].hi[0])
tt=brentq(Dt,1.0,1.4,xtol=1e-15); d0=model.tau_quantities(IV(np.array([tt]))); Et=0.5*(d0['e'].lo[0]+d0['e'].hi[0])
log(f"# kf3: E_t={Et!r} tau_t={tt!r}")
def tilt_bound(q,e,adir,u,ks,v0):
    """C-NEAR 4.2 minorant with r*=1+u, k*=ks, tau=u^2/ks^2: l = F(r*)+F'(r*)(m-r* k)/k* - tau(k-k*)^2, eps=0."""
    rho=1.0+u; phis=float(f(u)); gp=float(fp(u)); tau=u*u/(ks*ks)
    beta=gp/ks; gl=-gp*rho/ks; gam=gl+2*tau*ks; c0=phis-tau*ks*ks   # l = c0 + beta m + gam k - tau k^2
    Pl,vl,nrm,pr=joint.Psi_tilt(q,e,c,p,adir,beta,gam,tau,v0.copy())
    return Pl-c0,nrm
for de in (1.5e-5,5e-6,1e-6,0.0):
    e=Et-de; Q=tq(e); S2=2*pair.Sigma(e,c,p); dd=-Q['D']
    log(f"# e=E_t-{de:.1e}: d={dd:.4e} kappa={Q['kappa']:.6f} Vy={Q['Vy']:.6f} ybar={Q['ybar']:.6f} kappa*Vy={Q['kappa']*Q['Vy']:.6f}")
    rows=[]
    for q in (2e-4,5e-4,1e-3,2e-3):
        P,v,B,WW,n,adir,k,m=joint.plugin(q,e,c,p)
        u=m/k-1.0
        rows.append((q,u,k))
        line=f"q={q:.1e} Psi-2S={P-S2:+.4e} u={u:+.5e} k*={k:.6f}"
        if u>0:
            up,nrm=tilt_bound(q,e,adir,u,k,v)
            line+=f" cnear(up-2S)/q^3={(up-S2)/q**3:+.5f} (res {nrm:.0e})"
            r=joint.bound(q,e,c,p,v0=v)
            line+=f" ct3-adapt(up-2S)/q^3={(r['up']-S2)/q**3:+.5f} eps={r['eps']:.1e}"
        log(line)
    qs=np.array([r[0] for r in rows]); us=np.array([r[1] for r in rows])
    A_,B_=np.polyfit(qs,us,1); log(f"  fit u ~ {A_:.5f} q {B_:+.4e}   (-d/Vy={-dd/Q['Vy']:+.4e})")
# fixed-slope tangent u_c = A q, k* = k(q->0), used for all e in a box reaching E_t (d_c=0)
A0=None
e=Et; P,v,B,WW,n,adir,k0,m=joint.plugin(1e-4,e,c,p); A0=(m/k0-1)/1e-4
log(f"# fixed slope A0={A0:.6f} (from E_t, q=1e-4), k0={k0:.6f}; a^2/Vy vs kappa printed above")
for de in (1e-5,3e-6,1e-6,3e-7,0.0):
    e=Et-de; S2=2*pair.Sigma(e,c,p); out=[]
    for q in (1e-4,3e-4,1e-3):
        P,v,B,WW,n,adir,k,m=joint.plugin(q,e,c,p)
        up,nrm=tilt_bound(q,e,adir,A0*q,k0,v)
        out.append(f"q={q:.0e}: (up-2S)/q^3={(up-S2)/q**3:+.5f} (Psi-2S)/q^3={(P-S2)/q**3:+.4f}")
    log(f"e=E_t-{de:.0e} "+"  ".join(out))
log("# DONE")
