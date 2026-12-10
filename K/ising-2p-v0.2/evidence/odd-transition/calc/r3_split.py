# Route (A), G = "component energies pinned": count only configurations whose 2-spin energy H_2/N is
# in a small window around the Palm value y2*(e).  Implemented by adding rows H_2(x^a)/N to the
# conditioned Gaussian vector of ../../odd-p/calc/rep.py (read-only import; Rep is subclassed, not edited).
#   Psi_S(q)  : pair exponent with both replicas pinned,  Phi3_S : triple with all three pinned.
#   (R1_S) Psi_S(q) > 2 Sigma ;  (R2_S) sup_q' Phi3_S(q,q,q') <= 2 Psi_S(q) - Sigma.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np, time
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../odd-p/calc')); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import rep, pair, core

class RepS(rep.Rep):
    def __init__(self,Q,e,c,p,y2fix,b=0.0):
        """y2fix: dict replica -> pinned value of H_2/N (None entries skipped)."""
        super().__init__(Q,e,c,p,b)
        n,T,dS=self.n,self.T,self.dimS
        # rebuild L with extra rows; K blocks: total ordering (2-spin block sums, p-spin block sums)
        pins=[(a,v) for a,v in y2fix.items() if v is not None]
        Lold=np.zeros((dS+n,2*dS))
        for j in range(dS): Lold[j,j]=1; Lold[j,dS+j]=1
        for a in range(n):
            for t in range(T): Lold[dS+a,a*T+t]=1/2; Lold[dS+a,dS+a*T+t]=1/p
        Lx=np.zeros((len(pins),2*dS))
        for i,(a,v) in enumerate(pins):
            for t in range(T): Lx[i,a*T+t]=1/2
        L=np.vstack([Lold,Lx])
        # recover Kt from G = Lold Kt Lold^T is not possible; rebuild Kt as in rep.Rep
        Kt=self._Kt(Q,c,p)
        G=L@Kt@L.T
        ev=np.concatenate([self.e,[v for _,v in pins]])
        Gtt=G[:dS,:dS]; Gte=G[:dS,dS:]; Gee=G[dS:,dS:]
        Gi=np.linalg.inv(Gee); self.mean=Gte@Gi@ev
        self.Lc=np.linalg.cholesky(Gtt-Gte@Gi@Gte.T)
        self.const=-0.5*ev@Gi@ev
    def _Kt(self,Q,c,p):
        n,T,dS=self.n,self.T,self.dimS; types=self.types; w=self.w
        f1=lambda k,ck,q: ck*k*q**(k-1)/2
        f2=lambda k,ck,q: ck*k*(k-1)*q**(k-2)/2
        def Kk(k,ck):
            K=np.zeros((dS,dS))
            for a in range(n):
                for bb in range(n):
                    q=Q[a,bb]
                    for t1 in range(T):
                        for t2 in range(T):
                            s1,s2=types[t1],types[t2]
                            v=w[t1]*w[t2]*s1[a]*s1[bb]*s2[a]*s2[bb]*f2(k,ck,q)
                            if t1==t2: v+=w[t1]*s1[a]*s1[bb]*f1(k,ck,q)
                            K[a*T+t1,bb*T+t2]=v
            return K
        Kt=np.zeros((2*dS,2*dS)); Kt[:dS,:dS]=Kk(2,c); Kt[dS:,dS:]=Kk(p,1-c)
        return Kt

def PhiS(Q,e,c,p,y2fix,v0=None):
    prob=RepS(Q,e,c,p,y2fix)
    if v0 is None:
        r,mu=pair.init_q0(e,c,p)
        tt=np.concatenate([prob.w*r for a in range(prob.n)])
        z=np.linalg.solve(prob.Lc,tt-prob.mean)
        v0=np.concatenate([z,np.full(prob.n*prob.T,mu)])
    v,Gv,nrm=rep.solve(prob,v0)
    return prob.ent+Gv,v,nrm

def Q3(q,qq): return np.array([[1,q,q],[q,1,qq],[q,qq,1]],float)
def Q2(q): return np.array([[1,q],[q,1]],float)

if __name__=='__main__':
    c,p,e=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
    qs=[float(s) for s in sys.argv[4].split(',')]; dq=float(sys.argv[5]) if len(sys.argv)>5 else 0.02
    S=float(core.Sigma(e,c,p)); y2=float(core.opt_y2(e,c,p)[0])
    print(f"# c={c} p={p} e={e} Sigma={S:.10f} y2*={y2:.8f}",flush=True)
    t0=time.time()
    for q in qs:
        P0,_,n0=rep.Phi(Q2(q),e,c,p)
        Pp,_,n1=PhiS(Q2(q),e,c,p,{0:y2,1:y2})
        P1,_,n2=PhiS(Q2(q),e,c,p,{0:y2})
        print(f"q={q:.4f} Psi={P0:.9f} Psi_pin_x={P1:.9f} Psi_pin_all={Pp:.9f} Psi-2S={P0-2*S:+.3e} PsiS-2S={Pp-2*S:+.3e} resid={max(n0,n1,n2):.1e}",flush=True)
        for mode,fix3,tgt in (("all",{0:y2,1:y2,2:y2},2*Pp-S),("x",{0:y2},2*P1-S),("none",{},2*P0-S)):
            grid=np.round(np.arange(2*q-1+dq,1-dq/2,dq),6)
            st=int(np.argmin(abs(grid-q*q))); best=(-np.inf,None); out={}
            for d in (1,-1):
                v=None if d==1 else out.get(grid[st])
                idx=range(st,len(grid)) if d==1 else range(st-1,-1,-1)
                for j in idx:
                    try:
                        val,v,nr=PhiS(Q3(q,grid[j]),e,c,p,fix3,v0=v)
                    except Exception as ex:
                        v=None; continue
                    if d==1 and j==st: out[grid[st]]=v
                    if nr>1e-8: continue
                    if val-tgt>best[0]: best=(val-tgt,grid[j],nr)
            print(f"   pin={mode:4s} max_q' D3={best[0]:+.4e} at q'={best[1]} resid={best[2]:.1e} ({time.time()-t0:.0f}s)",flush=True)
