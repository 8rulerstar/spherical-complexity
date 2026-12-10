# Bisection for e_sm = sup{e : max_{q!=0} Psi(q;e)-2Sigma(e) < 0} on [e_lo,e_hi].  [numerical only]
# The max is over the continuation grid dq (default .002, |q|<=.995) plus a golden refinement at the grid maximiser.
import sys, numpy as np, pair
from scipy.optimize import minimize_scalar
c=float(sys.argv[1]); p=int(sys.argv[2]); lo=float(sys.argv[3]); hi=float(sys.argv[4]); dq=float(sys.argv[5]) if len(sys.argv)>5 else 0.002
def maxdev(e):
    qs,d,res,S=pair.scan_q(e,c,p,dq=dq,qmax=0.995); m=np.abs(qs)>1e-9
    j=int(np.argmax(np.where(m,d,-np.inf))); q0=qs[j]
    a,b=q0-dq,q0+dq
    if a<=0<=b: a,b=(1e-4,b) if q0>0 else (a,-1e-4)
    r=minimize_scalar(lambda q:-(pair.Psi(q,e,c,p)[0]-2*S),bounds=(a,b),method='bounded',options={'xatol':1e-6})
    return max(-r.fun,d[j]),r.x
print(f"# c={c} p={p} bracket [{lo},{hi}] dq={dq}",flush=True)
for e in (lo,hi):
    m,q=maxdev(e); print(f"{e:.9f} maxdev={m:+.3e} q={q:+.4f}",flush=True)
for it in range(22):
    mid=(lo+hi)/2; m,q=maxdev(mid); print(f"{mid:.9f} maxdev={m:+.3e} q={q:+.4f}",flush=True)
    if m<0: lo=mid
    else: hi=mid
print(f"# threshold in [{lo:.9f},{hi:.9f}]")
