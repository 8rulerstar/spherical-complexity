# Condition (e) of T_Omega at (c,p)=(0.9,3), b=0:  sup_{0<q<=QN} (Psi(q;e,e) - 2Sigma(e)) < 1/16  for e in tau-boxes [TAU_LO, tau_t].
# Psi <= U(q;tau) (certify-even sec.4 path upper bound, exactly as odd-p-trunc/calc/cont/cn3.py), U = 2Sigma + q^2 f(q),
# f = A2 + a3 q + ... + a8 q^6 + R q^7 (tm.TM, order 8), a0=2Sigma, a1=0 analytic (cn3.py:5), A2 = min(computed a2, kappa_lo D(tau_hi)/2).
# Per q-cell X: sup (U-2Sigma) <= (X^2 (A2 + X r)).hi with r = a3 + ... + R X^6.  Reports the max over boxes and cells.
# The other q (q<0, q>=0.12) already have Psi<2Sigma certified (CERT-CONT.md:19-24), so this closes (e) on e in [e(TAU_LO), E_t).
# usage: python3 cond_e.py TAU_LO TW QN NC
import os,sys,time
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
PKG=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../manuscript/ising-2p-v0.1/evidence/odd-p-trunc/calc/cont'))
sys.path.insert(0,PKG)
import numpy as np, m3, iv, pair
from m3 import model
from iv import IV
from tm import TM
NORD=8; c,p=0.9,3
TAU_LO=float(sys.argv[1]); TW=float(sys.argv[2]); QN=float(sys.argv[3]); NC=int(sys.argv[4])
t00=time.time()
def log(*a): print(*a,flush=True)
log(f"# cond_e: c=0.9 p=3 b=0, TM order {NORD}, q in (0,{QN}], tau from {TAU_LO}, width {TW}, {NC} q-cells; bound target 1/16")
def Dpt(t): return model.tau_quantities(IV(np.array([t])))['D']
lo,hi=1.0,1.4
assert Dpt(lo).hi[0]<0 and Dpt(hi).lo[0]>0
for _ in range(200):
    mid=0.5*(lo+hi)
    if mid in (lo,hi): break
    d=Dpt(mid)
    if d.hi[0]<0: lo=mid
    elif d.lo[0]>0: hi=mid
    else: break
TT_LO,TT_HI=lo,hi
assert Dpt(TT_LO).hi[0]<0 and Dpt(TT_HI).lo[0]>0
log(f"# tau_t in [{TT_LO!r},{TT_HI!r}]; e(TAU_LO) in [{model.tau_quantities(IV(np.array([TAU_LO])))['e'].lo[0]!r},..]")
def zm2(t):
    d=model.tau_quantities(IV(np.array([t]))); e=float(d['e'].mid()[0])
    h=0.01; P0,v0,_=pair.Psi(0.0,e,c,p); out=[]
    for q in (h,-h):
        P,v,_=pair.Psi(q,e,c,p,v0=v0); pr=pair.PairProblem(q,e,c,p); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
    pr=pair.PairProblem(0,e,c,p); z0=np.linalg.solve(pr.Lc.T,v0[:4])
    return np.concatenate([(out[0][0]+out[1][0]-2*z0)/(2*h*h),(out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)])
tg=np.linspace(TAU_LO,TT_HI,21); Z2=np.array([zm2(t) for t in tg])
ed=[TAU_LO+i*TW for i in range(int((TT_HI-TAU_LO)/TW)+1)]; ed=[x for x in ed if x<TT_HI]+[TT_HI]
assert ed[-1]==TT_HI
T=IV(np.array(ed[:-1]),np.array(ed[1:])); n=len(ed)-1; tc=T.mid(); last=np.array(ed[1:])>TT_LO
d,z0,z1,m0,m1,D1=model.path_coeffs(T)
Z=[np.interp(tc,tg,Z2[:,i]) for i in range(8)]
q=TM.var(NORD,QN,(n,))
zeta=[q*z1[i]+z0[i]+q.sqr()*IV(Z[i]) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(Z[4+i]) for i in range(4)]
U=model.pair_upper(q,d['e'],zeta,mu)
S2=d['Sig']*2.0
assert np.all((U.a[0].lo<=S2.hi)&(U.a[0].hi>=S2.lo)) and np.all((U.a[1].lo<=0)&(U.a[1].hi>=0)), "a0/a1 consistency"
Db=model.tau_quantities(IV(T.hi))['D'].hi
a2a=np.where(last,0.0,np.where(Db<=0,iv.up(d['kappa'].lo*Db*0.5),np.inf))
A2=np.minimum(U.a[2].hi,a2a)
XS=np.linspace(0,QN,NC+1); sup=np.full(n,-np.inf)
for i in range(1,NC+1):
    X=IV(XS[i-1],XS[i]); r=U.R
    for k in range(NORD,2,-1): r=r*X+U.a[k]
    v=(X.sqr()*(r*X+A2)).hi
    sup=np.maximum(sup,iv.up(v))
log(f"# a3 range [{U.a[3].lo.min():+.5f},{U.a[3].hi.max():+.5f}] |R|max {np.max(np.maximum(abs(U.R.lo),abs(U.R.hi))):.3e}")
log(f"# RESULT boxes {n}: max over boxes and q in (0,{QN}] of upper bound on Psi-2Sigma = {sup.max():.4e}; < 1/16: {bool(sup.max()<1/16)}; e from {d['e'].lo[0]!r} to E_t ({time.time()-t00:.0f}s)")
assert sup.max()<1/16
log("# DONE")
