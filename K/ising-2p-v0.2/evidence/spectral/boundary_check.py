# [Num] checks for PROOF.md Sec 2 (gaps a,b): (1) coercivity bounds on K at random targets,
# (2) global scan of hb -> Qp - inner over hb in [-3,1.999] vs the local optimizer used in ucalc.py,
# (3) sup_v Phi_e(2,v) (old usc argument only bounds by this) vs U-log2.
import sys; sys.path.insert(0,'.')
from mixspec import *
rng=np.random.default_rng(1)
for c,p,e in [(0.9,3,0.70),(0.8,4,0.70),(0.6,6,0.73)]:
    m=Mix(c,p); CBi=np.linalg.inv(m.C+m.B); Ci=np.linalg.inv(m.C)
    worst=[np.inf,np.inf,np.inf]
    for _ in range(30):
        hb=rng.uniform(-2.5,2.5); r=rng.uniform(0.3,3.0); v=np.exp(rng.uniform(np.log(0.02),np.log(6)))
        Kv=max(m.K(hb,r,v)[0],m.K0(hb,r)[0]); w=np.array([hb,r])  # K>=K0; BFGS alone can stall (one case at c=.9)
        worst[0]=min(worst[0],Kv-0.5*w@Ci@w)            # (i) K >= w C^-1 w /2
        worst[1]=min(worst[1],Kv-(v/4+hb*hb/4-0.5*LOG2)) # (ii)
        worst[2]=min(worst[2],Kv-(0.5*np.log(1/v)-0.5))  # (iii)
    S,hbs=m.ann(e); Uv,hbU=m.U(e,hbs)
    grid=np.linspace(-3,1.999,251)
    g=[m.Qp(h,m.r_of(e,h))-m.inner(h,m.r_of(e,h)) for h in grid]
    i=int(np.argmax(g))
    r2=m.r_of(e,2.0); sv=max(m.Qp(2.0,r2)-m.K(2.0,r2,v)[0] for v in np.linspace(0.05,3,60))
    print("c=%g p=%d e=%.3f  min slack (i)=%.3e (ii)=%.3e (iii)=%.3e | U-log2=%.6f at hb=%.4f; grid max=%.6f at hb=%.3f; Phi_e(1.999 grid end)=%.4f; sup_v Phi_e(2,v)=%.6f"%(
        c,p,e,*worst,Uv-LOG2,hbU,g[i],grid[i],g[-1],sv),flush=True)
