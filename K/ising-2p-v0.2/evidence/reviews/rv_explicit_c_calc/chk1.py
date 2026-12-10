# Independent mpmath checks: (1) tau_quantities Sig/e/D enclose mpmath values at points;
# (2) sigma_lower_chord <= true Sigma (sup over y2 by mpmath); (3) E_t(c) <= E_H from taurange; e(tau_L)<=1/2.
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../explicit-c/calc'))
import numpy as np, mpmath as mp, modelc as M, taurange
from iv import IV
mp.mp.dps=30
p=4
def s(t): return mp.npdf(t)/mp.ncdf(t)
def J(u):   # J(u)=inf_mu [mu^2/2+log Phi(u+mu)] ; stationary at tau with tau+s(tau)=u
    tau=mp.findroot(lambda t: t+s(t)-u, u-0.5 if u>1 else -1/u)
    return mp.log(mp.ncdf(tau))+s(tau)**2/2
def Sigma(e,c):
    S0=mp.sqrt(2-c)
    f=lambda y2: J((2*y2+4*(e-y2))/S0)-y2**2/c-(e-y2)**2/(1-c)
    # concave in y2: maximise by root of derivative (numeric diff)
    y=mp.findroot(lambda y2: mp.diff(f,y2), c*e)
    return mp.log(2)+f(y), y
def pt(c,tau):
    c=mp.mpf(c); m=s(tau); u=tau+m; S0=mp.sqrt(2-c); A=2-c
    y2=(S0*u-8*(1-c)*m/(2*S0))/(2+4*(1-c)/c); k=2*m/(2*S0)+y2/c; yp=(1-c)*k; e=y2+yp
    Sig=mp.log(2)+mp.log(mp.ncdf(tau))+m**2/2-y2**2/c-(1-c)*k**2
    ybar=2*y2/mp.sqrt(c); Vy=1-(c/A)*m*u; D=ybar+Vy-2
    return e,Sig,D
bad=0
for c in (0.5625,0.75,0.96875,0.9990234375):
    for tau in (0.6,1.0,1.4):
        e,Sig,D=pt(c,mp.mpf(tau))
        M.set_c(IV(c)); d=M.tau_quantities(IV(np.array([tau])))
        ok=all(d[k].lo[0]<=float(v)<=d[k].hi[0] for k,v in (('e',e),('Sig',Sig),('D',D)))
        St,_=Sigma(e,mp.mpf(c))
        print(f"c={c} tau={tau} e={float(e):.6f} Sig_tau={float(Sig):.10f} Sig_sup={float(St):.10f} enclosed={ok}")
        bad+= (not ok) or abs(St-Sig)>1e-12
# (2) chord lower bound vs true Sigma at boxes
from scipy.special import ndtr
def mills(t): return np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t)
def tau_of_u(u):
    lo,hi=-30.0,30.0
    for _ in range(70):
        mid=0.5*(lo+hi)
        if mid+mills(mid)<u: lo=mid
        else: hi=mid
    return lo,hi
for (c,e,kp) in ((0.5625,0.6,None),(0.9,0.55,None),(0.998046875,0.65,None),(0.75,0.7,None)):
    S,y2=Sigma(mp.mpf(e),mp.mpf(c)); kpt=float((e-y2)/(1-c))
    for kk in (kpt,kpt*0.9,kpt*1.2):
        us=(2*e+2*(1-c)*kk)/np.sqrt(2-c)
        ta=tau_of_u(us-0.01)[0]; tb=tau_of_u(us+0.01)[1]
        M.set_c(IV(c)); L=M.sigma_lower_chord(IV(e),np.array(kk),np.array(ta),np.array(tb))
        print(f"chord c={c} e={e} kp={kk:.4f} lower=[{L.lo:.10f},{L.hi:.10f}] true={float(S):.10f} ok={L.hi<=float(S)+1e-15 or L.lo<=float(S)}")
        bad+= not (L.lo<=float(S))
# (3) E_t(c) vs taurange E_H, e(tau_L)<=1/2 at the c-box [9/16, 73/128] and [127/128,1)
for clo,chi in ((0.5625,0.5703125),(0.9921875,1.0)):
    tL,tH,EH=taurange.tau_range(clo,chi,0.5)
    for c in (clo,0.5*(clo+chi),chi-2**-20):
        tt=mp.findroot(lambda t: pt(c,t)[2],1.0); Et=pt(c,tt)[0]; eL=pt(c,mp.mpf(tL))[0]
        print(f"box[{clo},{chi}] c={c}: E_t={float(Et):.9f} <= EH={EH:.9f}: {Et<=EH}; e(tL)={float(eL):.6f}<=0.5: {eL<=0.5}; tau_t={float(tt):.6f} in ({tL:.6f},{tH:.6f})")
        bad+= not(Et<=EH and eL<=0.5 and tL<tt<tH)
print("BAD",bad)
