# Find e_* = inf{e<=E_t : max_{q != 0} Psi(q;e)-2Sigma(e) >= 0} (small-q bump from odd q^3 term).  [numerical only]
import sys, numpy as np, pair
sys.path.insert(0,'../../annealed/calc'); import core
from scipy.optimize import brentq, minimize_scalar
c=float(sys.argv[1]); p=int(sys.argv[2])
D=lambda e: float(core.spectral(e,c,p)[2]); Et=brentq(D,0.4,1.0,xtol=1e-13)
def d(q,e,S=None):
    S=pair.Sigma(e,c,p) if S is None else S
    return pair.Psi(q,e,c,p)[0]-2*S
def taylor(e,h=0.01):
    S=pair.Sigma(e,c,p); f={k:d(k*h,e,S) for k in (-3,-2,-1,1,2,3)}; f[0]=0.0
    d2=(-f[2]+16*f[1]-30*f[0]+16*f[-1]-f[-2])/(12*h*h)
    d3=(f[2]-2*f[1]+2*f[-1]-f[-2])/(2*h**3)
    d4=(-f[3]+12*f[2]-39*f[1]+56*f[0]-39*f[-1]+12*f[-2]-f[-3])/(6*h**4)
    return d2,d3,d4
def maxdev(e):
    qs,dd,res,S=pair.scan_q(e,c,p,dq=0.002,qmax=0.4); m=np.abs(qs)>1e-9
    j=int(np.argmax(np.where(m,dd,-np.inf))); return dd[j],qs[j]
print(f"# c={c} p={p} E_t={Et:.10f}")
d2,d3,d4=taylor(Et); print(f"# at E_t: Psi''={d2:.3e} Psi'''={d3:.6f} Psi''''={d4:.6f}")
for e in np.linspace(Et-float(sys.argv[3]),Et,int(sys.argv[4])):
    m,q=maxdev(e); print(f"{e:.6f} D={D(e):+.5f} max_dev={m:+.3e} at q={q:+.3f}",flush=True)
