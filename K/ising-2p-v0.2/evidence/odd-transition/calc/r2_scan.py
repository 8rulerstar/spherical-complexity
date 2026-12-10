# Planted (Palm) second-moment check, condition (R2) of TRANSITION.md.
#   D3(q') = Phi_3((q,q,q');e) - [2 Psi(q;e,e) - Sigma(e)]   ([수치만])
# (R1): Psi(q)-2Sigma > 0. (R2): sup_{q'} D3(q') <= 0.  Cauchy-Schwarz forces sup >= 0.
# usage: r2_scan.py c p e [q] [dq']   (q omitted: argmax of Psi-2Sigma over q in [0.05,0.95], grid .01 then refine)
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, time, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../odd-p/calc')); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
import pair, rep   # read-only imports
c,p,e=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
S=pair.Sigma(e,c,p)
t0=time.time()
if len(sys.argv)>4 and sys.argv[4]!='auto':
    q=float(sys.argv[4])
else:
    qs,d,res,_=pair.scan_q(e,c,p,qmax=0.95,dq=0.01)
    m=qs>=0.05; i=np.argmax(d[m]); q=qs[m][i]
    # golden refine
    from scipy.optimize import minimize_scalar
    r=minimize_scalar(lambda x:-(pair.Psi(x,e,c,p)[0]-2*S),bounds=(q-0.01,q+0.01),method='bounded',options={'xatol':1e-6})
    q=r.x
P,vq,nq=pair.Psi(q,e,c,p)
target=2*P-S
print(f"# c={c} p={p} e={e} Sigma={S:.10f} q={q:.6f} Psi-2Sigma={P-2*S:+.6e} resid={nq:.1e} target=2Psi-Sigma={target:.10f} ({time.time()-t0:.0f}s)",flush=True)
dq=float(sys.argv[5]) if len(sys.argv)>5 else 0.02
lo=2*q-1
grid=np.round(np.arange(lo+dq, 1-dq/2, dq),6)
# start continuation from q'=q^2 (conditionally-independent sign pattern), go both ways
start=int(np.argmin(abs(grid-q*q)))
out={}
for direction in (1,-1):
    v=None
    idx=range(start,len(grid)) if direction==1 else range(start-1,-1,-1)
    if direction==-1: v=out[grid[start]][2]
    for j in idx:
        qq=grid[j]
        try:
            val,v,nrm=rep.Phi(np.array([[1,q,q],[q,1,qq],[q,qq,1]]),e,c,p,v0=v)
        except Exception as ex:
            print(f"{qq:+.4f} FAIL {ex}",flush=True); v=None; continue
        out[qq]=(val-target,nrm,v)
        print(f"{qq:+.4f} D3={val-target:+.6e} resid={nrm:.1e} ({time.time()-t0:.0f}s)",flush=True)
ks=sorted(out); vals=np.array([out[k][0] for k in ks])
i=int(np.argmax(vals))
print(f"# max D3={vals[i]:+.6e} at q'={ks[i]:+.4f}; q^2={q*q:.4f}; max resid={max(out[k][1] for k in ks):.1e}")
