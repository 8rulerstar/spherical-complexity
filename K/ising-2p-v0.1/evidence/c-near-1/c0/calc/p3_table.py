# [numerical only] p=3 table over c: E_t(c), U = Psi'''(0)/6 at E_t, a (truncation slope), G (cubic comparison), U/G,
# predicted width U^2/(2 kap |a4| D'), and the bisected unconditional-pair end e_sm(c) (max over 0<|q|<=0.998 of Psi-2Sigma).
# Imports ../../calc/coef.py, ../../../second-moment/calc/pair.py, ../../../odd-p-trunc/calc/trunc.py read-only (no edits).
# Also a coarse e-grid on [e_1, e_sm) checking that no violation appears below e_sm (dq=0.002).
# usage: p3_table.py c1,c2,...  [n_e_check=12]
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../..'))
for d in ('second-moment/calc','annealed/calc','odd-p-trunc/calc','c-near-1/calc'): sys.path.insert(0,R+'/'+d)
import pair, core, coef
from scipy.optimize import brentq, minimize_scalar
p=3; DQ=0.002; QMAX=0.998
def maxdev(e,c):
    qs,d,res,S=pair.scan_q(e,c,p,dq=DQ,qmax=QMAX); m=np.abs(qs)>1e-12
    j=int(np.argmax(np.where(m,d,-np.inf))); q0=qs[j]; a,b=q0-DQ,q0+DQ
    if a<=0<=b: a,b=(1e-5,b) if q0>0 else (a,-1e-5)
    r=minimize_scalar(lambda q:-(pair.Psi(q,e,c,p)[0]-2*S),bounds=(a,b),method='bounded',options={'xatol':1e-8})
    return (max(-r.fun,d[j]), r.x if -r.fun>d[j] else q0), res.max()
cs=[float(x) for x in sys.argv[1].split(',')]; NE=int(sys.argv[2]) if len(sys.argv)>2 else 12
print("# p=3 cols: c E_t U a G U/G kap Vy D'(E_t) a4 pred_width | e_sm bracket, width E_t-e_sm, q at threshold | grid check below e_sm",flush=True)
for c in cs:
    t0=time.time()
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
    yb,Vy,D,_,_,_=core.spectral(Et,c,p); kap=Vy*(yb+2-Vy)/(2-Vy)
    d2,d3,d4=coef.taylor(Et,c,p,0.01); U=d3/6; a4=d4/24
    a,_=coef.slope_a(Et,c,p); G=coef.G_cubic(kap,Vy,a)
    h=1e-5; Dp=(float(core.spectral(Et+h,c,p)[2])-float(core.spectral(Et-h,c,p)[2]))/(2*h)
    pred=U*U/(2*kap*abs(a4)*Dp)
    print(f"c={c} E_t={Et:.10f} U={U:+.6e} a={a:.6f} G={G:.6f} U/G={U/G:+.5f} kap={kap:.5f} Vy={Vy:.6f} D'={Dp:.5f} a4={a4:+.5f} pred_width={pred:.4e}",flush=True)
    # bracket for e_sm: find lo with maxdev<0 by stepping down from E_t
    w=max(4*pred,1e-7); hi=Et; lo=Et-w
    while True:
        (m,q),_=maxdev(lo,c)
        if m<0: break
        hi=lo; w*=4; lo=Et-w
        if w>0.6: break
    for it in range(30):
        if hi-lo<max(1e-10,1e-4*(Et-lo)): break
        mid=(lo+hi)/2; (m,q),res=maxdev(mid,c)
        if m<0: lo=mid
        else: hi=mid
    (m_hi,q_hi),_=maxdev(hi,c)
    print(f"   e_sm in [{lo:.10f},{hi:.10f}] width E_t-e_sm={Et-lo:.4e} (pred {pred:.4e}, ratio {(Et-lo)/pred:.3f}) violating q at hi={q_hi:+.4f} maxdev(hi)={m_hi:+.2e}",flush=True)
    # coarse check below e_sm
    S=lambda e: float(core.Sigma(e,c,p)); e1=brentq(lambda e:S(e)-0.01,1e-4,0.45,xtol=1e-12)
    worst=(-np.inf,0,0)
    for e in np.linspace(e1,lo,NE):
        (m,q),res=maxdev(e,c)
        if m>worst[0]: worst=(m,e,q)
    print(f"   grid check e in [e_1={e1:.6f}, e_sm], {NE} pts: worst maxdev={worst[0]:+.3e} at e={worst[1]:.6f} q={worst[2]:+.4f} ({time.time()-t0:.0f}s)",flush=True)
