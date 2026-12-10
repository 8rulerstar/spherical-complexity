# Compare Psi''(0;e) (5-point finite difference of the saddle value, h=2e-3) with the closed form
#   kappa*D,  kappa = V_y (ybar + 2 - V_y)/(2 - V_y),  D = ybar + V_y - 2   (ybar, V_y from annealed/calc/core.spectral).
# Also Psi'(0) (central difference) and the sign factor ybar+2-V_y.   [numerical only]
import sys, numpy as np, pair
sys.path.insert(0,'../../annealed/calc'); import core
from scipy.optimize import brentq
def derivs(e,c,p,h=2e-3):
    P0,v0,_=pair.Psi(0,e,c,p); f={0:P0}
    for k in (-2,-1,1,2): f[k]=pair.Psi(k*h,e,c,p,v0=v0)[0]
    return (f[1]-f[-1])/(2*h), (-f[2]+16*f[1]-30*f[0]+16*f[-1]-f[-2])/(12*h*h)
print("# c p e  Psi'(0)  Psi''(0)  kappa*D  diff  ybar  V_y  ybar+2-V_y")
worst=0
for c,p in [(0.9,3),(0.8,3),(0.5,3),(0.9,4),(0.5,4),(0.8,6),(0.3,6),(0.99,3)]:
    S=lambda e: float(core.Sigma(e,c,p))
    lo=brentq(S,0.02,0.5) if S(0.02)<0 else 0.05
    for e in np.linspace(lo+0.01,0.85,8):
        if S(e)<=0: continue
        yb,Vy,D,Vg,l,m=[float(x) for x in core.spectral(e,c,p)]
        d1,d2=derivs(e,c,p); k=Vy*(yb+2-Vy)/(2-Vy)
        worst=max(worst,abs(d2-k*D))
        print(f"{c} {p} {e:.4f} {d1:+.1e} {d2:+.8f} {k*D:+.8f} {d2-k*D:+.1e} {yb:.4f} {Vy:.4f} {yb+2-Vy:.4f}",flush=True)
print("# worst |diff| =",worst)
