# D>0 and Sigma>0 just right of E_t at (c,p)=(0.9,3), b=0 [interval]: D(tau_hi_bracket)>0 and D'(tau)>0 on [TT_HI, TT_HI+W]
# (jet of the model.tau_quantities formula, checked bitwise as in kTM.py), Sigma lower bound by model.tau_quantities['Sig'].
# usage: python3 d_right.py W
import os,sys
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
PKG=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../manuscript/ising-2p-v0.1/evidence/odd-p-trunc/calc/cont'))
sys.path.insert(0,PKG)
import numpy as np, m3, iv
from m3 import model
from iv import IV
from jet import Jet
C=model.C; W=float(sys.argv[1])
def Dpt(t): return model.tau_quantities(IV(np.array([t])))['D']
lo,hi=1.0,1.4
for _ in range(200):
    mid=0.5*(lo+hi)
    if mid in (lo,hi): break
    d=Dpt(mid)
    if d.hi[0]<0: lo=mid
    elif d.lo[0]>0: hi=mid
    else: break
assert Dpt(lo).hi[0]<0 and Dpt(hi).lo[0]>0
def tq_formula(m,u):
    S0,P_,B0,A_=model.S0,model.P,model.B0,model.A
    R=B0+S0*u
    y2=(R-(float(P_*(P_-2))*(1.0-C)*m)/(2.0*S0))/(2.0+float(P_)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C); Vy=1.0-(C/A_)*(m*u)
    return dict(ybar=ybar,Vy=Vy,D=ybar+Vy-2.0)
for t in np.linspace(hi,hi+W,5):
    ref=model.tau_quantities(IV(np.array([t]))); mine=tq_formula(ref['m'],ref['u'])
    assert mine['D'].lo[0]==ref['D'].lo[0] and mine['D'].hi[0]==ref['D'].hi[0]
ed=np.linspace(hi,hi+W,201); T=IV(ed[:-1],ed[1:])
t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m; Dj=tq_formula(m,u)['D']
q=model.tau_quantities(T)
print(f"# tau_t in [{lo!r},{hi!r}], D(hi).lo={Dpt(hi).lo[0]:+.3e}>0")
print(f"# on tau in [{hi!r},{hi+W!r}] (e in [{q['e'].lo.min()!r},{q['e'].hi.max()!r}]): min D' = {Dj.c[1].lo.min():.4f}, min Sigma_lo = {q['Sig'].lo.min():.5f}, min ybar_lo = {q['ybar'].lo.min():.4f}")
assert Dj.c[1].lo.min()>0 and q['Sig'].lo.min()>0
print("# RESULT D>0 and Sigma>0 for e in (E_t, e(tau_t+W)] [interval]")
