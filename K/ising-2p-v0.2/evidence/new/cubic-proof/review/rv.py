# independent recomputation (reviewer). b=0. numbers only.
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'; os.environ['VECLIB_MAXIMUM_THREADS']='1'
import numpy as np, math, sys, time
from scipy.special import log_ndtr, ndtr
from scipy.optimize import brentq, minimize_scalar, minimize
c=float(sys.argv[1]); p=int(sys.argv[2])
xi1=c+(1-c)*p/2; xi2=c+(1-c)*p*(p-1)/2
a=math.sqrt(c)*(p-2)/(2*p)
rc=math.sqrt(c)/xi1; tau2=1-c/xi1
C=np.array([[1,math.sqrt(c)],[math.sqrt(c),xi1]]); B=np.array([[1,math.sqrt(c)],[math.sqrt(c),xi2]])
Qm=np.linalg.inv(C)-np.linalg.inv(C+B)
T=np.array([[a,1/p],[0,1]]); M=T@(C+B)@T.T; Mi=np.linalg.inv(M)
def s(t): return math.exp(-0.5*t*t-0.5*math.log(2*math.pi)-log_ndtr(t))
def tof(u): return brentq(lambda t:t+s(t)-u,-60,60,xtol=1e-15)
def J(u):
    t=tof(u); return log_ndtr(t)+s(t)**2/2
def Jpp_formula(u):
    t=tof(u); w=s(t)*(t+s(t)); return -w/(1-w)
def F(e,r): return J(r/math.sqrt(xi1))-0.5*np.array([e,r])@Mi@np.array([e,r])
def rstar(e):
    res=minimize_scalar(lambda r:-F(e,r),bounds=(1e-6,20),method='bounded',options={'xatol':1e-13})
    return res.x
def stats(e):
    r=rstar(e); t=tof(r/math.sqrt(xi1)); V=1-s(t)*(t+s(t))
    hb=(e-r/p)/a; Vy=1-(c/xi1)*(1-V); return r,hb,Vy,hb+Vy-2,math.log(2)+F(e,r)
# J'' check
print(f"c={c} p={p} xi'={xi1:.6f} M11={M[0,0]:.12f} detM={np.linalg.det(M):.10f} a^2(1-c)p^2={a*a*(1-c)*p*p:.10f}")
for u in [0.1,0.5,1.0,2.0]:
    h=1e-3; fd=(J(u+h)-2*J(u)+J(u-h))/h**2
    print(f"  J''({u}) fd={fd:.8f} formula={Jpp_formula(u):.8f}")
# E_t and K
Et=brentq(lambda e:stats(e)[3],0.55,0.85,xtol=1e-14)
r0,hb0,Vy0,D0,S0=stats(Et)
def Dd(e): return stats(e)[3]
h1,h2=2e-3,1e-3
d1=(Dd(Et+h1)-Dd(Et-h1))/(2*h1); d2=(Dd(Et+h2)-Dd(Et-h2))/(2*h2); Dp=(4*d2-d1)/3
K=Dp**3/(6*Vy0**3)
print(f"  E_t={Et:.8f} Sigma(E_t)={S0:.6f} Vy={Vy0:.6f} D'={Dp:.6f} K={K:.5f} r_sp=1-Vy={1-Vy0:.4f} c/xi'={c/xi1:.4f}")
# Lemma A numeric: phi''(hb) <= -1/(2(1-c))
for e in [Et,Et+0.02]:
    r,hb,_,_,_=stats(e)
    for dh in [-0.5,-0.1,0,0.1,0.3]:
        h=hb+dh; ph=lambda x:F(e,p*(e-a*x)); hh=1e-3
        if p*(e-a*(h+hh))<=0: continue
        pp=(ph(h+hh)-2*ph(h)+ph(h-hh))/hh**2
        print(f"  e={e:.4f} hb={h:.3f} phi''={pp:.5f} bound={-1/(2*(1-c)):.5f}")
# Lambda_b closed form, b=0
def Lam(th):
    al,la,ga=th
    if ga>=0.5: return np.inf
    q=1-2*ga*tau2; A=ga*rc**2/q; Bq=la+al*rc/q; C0=al*al*tau2/(2*q); P=1/xi1-2*A
    return -0.5*math.log(q)-0.5*math.log(xi1*P)+Bq*Bq/(2*P)+log_ndtr(Bq/math.sqrt(P))+C0
def Kb(hb,r,v,th0=None):
    obj=lambda th: Lam(th)-(th[0]*hb+th[1]*r+th[2]*(hb*hb+v)) if th[2]<0.5 else 1e10
    x0=np.zeros(3) if th0 is None else th0
    res=minimize(obj,x0,method='BFGS',options={'gtol':1e-11})
    res=minimize(obj,res.x,method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-15,'maxiter':4000})
    return -res.fun,res.x
def K0(hb,r): return (hb-rc*r)**2/(2*tau2)+r*r/(2*xi1)-J(r/math.sqrt(xi1))
def Q(hb,r): w=np.array([hb,r]); return 0.5*w@Qm@w
r,hb,Vy,_,_=stats(Et+0.01)
for dv in [-0.05,0,0.05]:
    kb,_=Kb(hb,r,Vy+dv); print(f"  check Kb(Vy{dv:+})-K0={kb-K0(hb,r):.3e}")
def f(u): return 0.5*(math.log1p(u)-u+u*u/2)
def uc(v,k): return max(0.,min(1.,v/k-1))
# Sigma-U by direct 2D minimisation of Sigma-log2-Phi+f
for dd in [0.005,0.01,0.02]:
    e=Et+dd; r,hb,Vy,D,S=stats(e); t0=time.time()
    def obj(x):
        h,v=x
        if h>2 or v<=0: return 1e3
        rr=p*(e-a*h)
        if rr<=0: return 1e3
        kb,_=Kb(h,rr,v)
        return S-math.log(2)-(Q(h,rr)-kb)+f(uc(v,2-h))
    res=minimize(obj,[hb,Vy-0.5*D],method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-14,'maxiter':600})
    us=D/(2-hb)
    print(f"  d={dd} e={e:.6f} Sigma-U={res.fun:.6e} f(u*)={f(us):.6e} Kd^3={K*dd**3:.6e} (S-U-f)/u*^4={(res.fun-f(us))/us**4:+.3f} at hb={res.x[0]:.5f}(hb*={hb:.5f}) v={res.x[1]:.5f}(v*={Vy:.5f}) {time.time()-t0:.1f}s")
