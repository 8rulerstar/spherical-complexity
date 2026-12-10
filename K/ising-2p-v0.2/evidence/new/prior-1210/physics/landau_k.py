# Landau (replica, small-overlap) physics prediction of the cubic deficit, compared with K=D'^3/(6Vy^3).
# Uses the in-house replica exponents (read-only import). Phi_n = n Sigma + sum_{a<b}[A q^2/2 + U q^3] + W sum_{a<b<c} q q q.
# 1RSB block m, extremize q then m: m*=3U/W, deficit = A^3/(48 W^2 (1-m*)) (my derivation).
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, numpy as np
EV='<evidence>'
sys.path.insert(0,EV+'/odd-p/calc'); sys.path.insert(0,EV+'/second-moment/calc'); sys.path.insert(0,EV+'/annealed/calc')
import rep, pair, core
from scipy.optimize import brentq
c=float(sys.argv[1]); p=int(sys.argv[2])
Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
yb,Vy,D,Vg,_,_=core.spectral(Et,c,p)
h=1e-5; Dp=(core.spectral(Et+h,c,p)[2]-core.spectral(Et-h,c,p)[2])/(2*h)
K=Dp**3/(6*Vy**3)
print(f"# c={c} p={p} E_t={Et:.8f} Vy={Vy:.6f} D'={Dp:.6f} K={K:.5f}",flush=True)
def A_of(e,hq=0.01):
    S=pair.Sigma(e,c,p); f={k:pair.Psi(k*hq,e,c,p)[0]-2*S for k in (-2,-1,1,2)}
    A1=(f[1]+f[-1])/hq**2; A2=(f[2]+f[-2])/(2*hq)**2; A=(4*A1-A2)/3   # A q^2/2 -> (f(h)+f(-h))=A h^2
    U=(f[2]-2*f[1]+2*f[-1]-f[-2])/(2*hq**3)/6
    return A,U,S
for d in (0.0,0.002,0.004,-0.002):
    A,U,S=A_of(Et+d); print(f"d={d:+.3f} A={A:+.6e} U={U:+.3e} Sigma={S:.6f}",flush=True)
dd=0.002; Ap=(A_of(Et+dd)[0]-A_of(Et-dd)[0])/(2*dd); kappa=Ap/Dp
print(f"# A'(E_t)={Ap:.6f} kappa=A'/D'={kappa:.6f}",flush=True)
S=pair.Sigma(Et,c,p)
def P3(q): return rep.Phi(np.array([[1,q,q],[q,1,q],[q,q,1]]),Et,c,p)[0]
r={}
for q in (0.01,-0.01,0.02,-0.02):
    r[q]=P3(q)-3*pair.Psi(q,Et,c,p)[0]+3*S; print(f"q={q:+.2f} f/q^3={r[q]/q**3:+.6f}",flush=True)
W1=(r[0.01]-r[-0.01])/(2*0.01**3); W2=(r[0.02]-r[-0.02])/(2*0.02**3); W=(4*W1-W2)/3
U=A_of(Et)[1]; m=3*U/W
Kl=Ap**3/(48*W**2*(1-m))
print(f"# W={W:.6f} U={U:.3e} m*={m:.4f}  K_Landau=A'^3/(48W^2(1-m*))={Kl:.5f}  K={K:.5f}  ratio={Kl/K:.5f}")
