import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, numpy as np
EV='<evidence>'
sys.path.insert(0,EV+'/theorem-T/calc'); sys.path.insert(0,EV+'/second-moment/calc')
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import checks
import pair
S=np.zeros((6,6)); S[0,1]=S[1,0]=S[2,3]=S[3,2]=1; S[4,4]=S[5,5]=1
for (c,p) in [(0.9,3),(0.7,3),(0.5,3),(0.8,4)]:
    hh=1e-5
    Gp=(pair.Gamma(hh,c,p)-pair.Gamma(-hh,c,p))/(2*hh)
    even=(Gp+S@Gp@S)/2
    sh=np.array([1,-1,0,0,0,0.]); shp=np.array([0,0,1,-1,0,0.])
    M3=(3*(1-c)/4 if p==3 else 0)*(np.outer(sh,shp)+np.outer(shp,sh))
    print(f"Gamma'(0) c={c} p={p}: |even part - M3| = {np.abs(even-M3).max():.2e}, |M3|={np.abs(M3).max():.3f}, |S G(0) S - G(0)|={np.abs(S@pair.Gamma(0,c,p)@S-pair.Gamma(0,c,p)).max():.1e}")
print("central diff dPsi/dq(0): c p e1 e2 | h: D(h) | D(h)/h^2")
for (c,p) in [(0.9,3),(0.7,3)]:
    for (e1,e2) in [(0.6,0.6),(0.5,0.65)]:
        out=[]
        for h in (4e-3,2e-3,1e-3,5e-4,2.5e-4):
            Pp,n1=checks.Psi12(h,e1,e2,c,p); Pm,n2=checks.Psi12(-h,e1,e2,c,p)
            D=(Pp-Pm)/(2*h); out.append(f"{h:.1e}:{D:+.3e} ({D/h**2:+.5f}) r={max(n1,n2):.0e}")
        print(c,p,e1,e2,' | '.join(out))
