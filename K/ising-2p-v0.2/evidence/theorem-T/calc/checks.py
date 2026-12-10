"""Numerical sanity checks for THEOREM-T.md (read-only imports of ../../second-moment/calc/pair.py).
(a) Psi(0;e1,e2) = Sigma(e1)+Sigma(e2)  (Lemma Q0)
(b) d/dq Psi(q;e1,e2) at q=0 equals 0 for e1 != e2  (Lemma Q1)
(c) 1D prefactor: N*((1/N)log psi_N(u) - J(u)) -> -0.5*log V(t(u))  (Lemma B, d=1), using annealed/logs/psi.log values
"""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE,'../../second-moment/calc'))
import pair
from scipy.stats import norm
from scipy.optimize import brentq

class PP(pair.PairProblem):
    def __init__(self,q,e1,e2,c,p,b=0.0):
        super().__init__(q,e1,c,p,b)
        G=self.G; Gtt=G[:4,:4]; Gte=G[:4,4:]; Gee=G[4:,4:]
        ev=np.array([e1,e2]); Gi=np.linalg.inv(Gee)
        self.mean=Gte@Gi@ev
        self.Lc=np.linalg.cholesky(Gtt-Gte@Gi@Gte.T)
        self.const=-0.5*ev@Gi@ev

def Psi12(q,e1,e2,c,p,b=0.0):
    pr=PP(q,e1,e2,c,p,b)
    r,mu=pair.init_q0(0.5*(e1+e2),c,p,b)
    tt=np.array([pr.w[0]*r,pr.w[1]*r,pr.w[0]*r,pr.w[1]*r])
    v0=np.concatenate([np.linalg.solve(pr.Lc,tt-pr.mean),[mu,mu,mu,mu]])
    v,Gv,it,nrm=pair.solve(pr,v0)
    return pair.LOG2+pair.Hbin(q)+Gv, nrm

print("(a),(b): c p e1 e2 | Psi(0)-S(e1)-S(e2) | dPsi/dq(0) (h=1e-3 central, also h=5e-4) | resid")
for (c,p) in [(0.9,3),(0.5,3),(0.8,4),(0.9,6)]:
    for (e1,e2) in [(0.5,0.6),(0.62,0.66),(0.45,0.70)]:
        P0,n0=Psi12(0.0,e1,e2,c,p)
        S=pair.Sigma(e1,c,p)+pair.Sigma(e2,c,p)
        ds=[]
        for h in (1e-3,5e-4):
            Pp,_=Psi12(h,e1,e2,c,p); Pm,_=Psi12(-h,e1,e2,c,p); ds.append((Pp-Pm)/(2*h))
        print(f"{c} {p} {e1} {e2} | {P0-S:+.2e} | {ds[0]:+.2e} {ds[1]:+.2e} | {n0:.1e}")

def mills(t): return np.exp(norm.logpdf(t)-norm.logcdf(t))
print("(c): u | J(u) | -0.5 log V | N*((1/N)logpsi_N - J) from annealed/logs/psi.log at N=100,200,400")
tab={0.5:(-0.717649,[-0.709215,-0.713433,-0.715544]),1.0:(-0.244033,[-0.240382,-0.242205,-0.243118]),1.5:(-0.081885,[-0.080258,-0.081069,-0.081476])}
for u,(J,vals) in tab.items():
    t=brentq(lambda t: t+mills(t)-u,-40,u+1); s=mills(t); V=1-s*(t+s)
    Jc=norm.logcdf(t)+s*s/2
    print(f"{u} | {Jc:.6f} (log {J}) | {-0.5*np.log(V):.4f} | "+" ".join(f"{N*(v-J):.4f}" for N,v in zip((100,200,400),vals)))
