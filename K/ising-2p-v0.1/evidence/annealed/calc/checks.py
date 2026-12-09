# Checks (i)-(iii) and spectral thresholds E_t, using core.py (independent of survey/calc).
from core import *
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr
import sys
def golden_max(f,lo,hi,tol=1e-11):
    r=minimize_scalar(lambda x:-f(x),bounds=(lo,hi),method='bounded',options={'xatol':tol}); return r.x,-r.fun
print("== (i) max_e Sigma(e) vs McKenna-Wu Thm 3.1 (22), h=gamma=0 ==")
for c,p in [(0.9,3),(0.5,3),(0.5,4),(0.3,6),(0.1,3),(0.7,5)]:
    xi,a,bb=xis(c,p)
    # MW: sup_{z>=0} log(2Phi(sqrt(b/a) z)) - z^2/2 ; root of derivative
    dz=lambda z: np.sqrt(bb/a)*mills(np.sqrt(bb/a)*z)-z
    z=brentq(dz,1e-9,20,xtol=1e-15); mw=LOG2+log_ndtr(np.sqrt(bb/a)*z)-z*z/2
    em,best=golden_max(lambda e: float(Sigma(e,c,p)),0.05,1.5)
    print(f"c={c} p={p}  MW={mw:.12f}  max_e Sigma={best:.12f}  diff={best-mw:.2e}  argmax e={em:.8f}")
print("== (ii) c=1 vs SK manuscript eq.(pars): Sigma=G-e^2, t+s=2e ==")
def sk_closed(e):
    t=brentq(lambda t: t+mills(t)-2*e,-60,60,xtol=1e-15); s=mills(t)
    return np.log(2*ndtr(t))+s*s/2-e*e, 2*e+1-s*(t+s)-2
for e in [0.3,0.5,0.6721329759,0.7,0.76]:
    S1=float(Sigma(e,1.0,3)); S2,D2=sk_closed(e); _,_,D1,*_=spectral(e,1.0,3)
    Sm=float(Sigma(e,1-1e-7,3)); Sm4=float(Sigma(e,1-1e-7,4))
    print(f"e={e}: ours(c=1)={S1:.12f} SK-closed={S2:.12f} diff={S1-S2:.1e} | mixed c=1-1e-7 p=3: {Sm:.9f} p=4: {Sm4:.9f} | D ours={float(D1):.10f} closed={D2:.10f}")
ec=brentq(lambda e: float(spectral(e,1.0,3)[2]),0.5,0.76,xtol=1e-14)
print(f"SK e_c (D=0) = {ec:.12f}   (manuscript: 0.6721329759..., interval [0.6721329756,0.6721329764])")
_,w0=golden_max(lambda e: float(Sigma(e,1.0,3)),0.2,1.0)
print(f"SK max_e Sigma = {w0:.10f}  (manuscript w(0)=0.19922849...)")
print("== (iii) pure p (c=0) vs McKenna-Wu Thm 6.1 (69) sup-inf and (72)-(73) ==")
for p in [3,4,5]:
    import math
    a=1/math.factorial(p-1); bb=1/math.factorial(p-2); kap=math.sqrt(math.factorial(p)/2)
    def Sig69(E):  # sup_{u>=0} inf_{t>=0}
        def inner(u):
            K=(p*E-np.sqrt(bb)*u)/np.sqrt(a)
            f=lambda t: np.log(2*ndtr(t+np.sqrt(bb/a)*u))-u*u/2+t*t/2-t*K
            r=minimize_scalar(f,bounds=(0,30),method='bounded',options={'xatol':1e-12}); return min(r.fun,f(0.0))
        return golden_max(inner,0,10)[1]
    def Sig72(E):
        x=brentq(lambda x:x+mills(x)-p*E/np.sqrt(a),-60,60,xtol=1e-15); s=mills(x)
        return np.log(2*ndtr(x))+s*s/2-math.factorial(p)*E*E/2
    emax,_=golden_max(lambda e: float(Sigma(e,0.0,p)),0.05,2)
    for E in [0.2*emax/kap, 0.5*emax/kap, 1.1*emax/kap, 1.3*emax/kap]:
        ours=golden_max(lambda e: float(Sigma(e,0.0,p)), kap*E, kap*E+3)[1]  # sup over e>=kap*E
        loc=float(Sigma(kap*E,0.0,p))
        print(f"p={p} E_MW={E:.6f}: MW(69)={Sig69(E):.10f} ours sup_(e>=kE)={ours:.10f} | MW(72)={Sig72(E):.10f} ours local={loc:.10f}")
print("== (3) spectral threshold E_t: D(E_t)=0 ==")
for p in [3,4,6]:
    for c in [0.999999,0.99,0.95,0.9,0.8,0.7,0.6,0.5]:
        try: et=brentq(lambda e: float(spectral(e,c,p)[2]),0.3,1.4,xtol=1e-13)
        except ValueError: print(f"p={p} c={c}: no sign change"); continue
        yb,Vy,D,Vg,_,_=spectral(et,c,p); S=float(Sigma(et,c,p))
        print(f"p={p} c={c}: E_t={et:.10f} Sigma(E_t)={S:.8f} ybar={float(yb):.8f} V_y={float(Vy):.8f}")
