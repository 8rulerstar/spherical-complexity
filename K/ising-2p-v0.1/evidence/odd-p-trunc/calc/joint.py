# Joint (re-optimised) truncated pair exponent: rigorous-direction UPPER bound by Lagrangian duality.
#   Psi_Omega(q) = sup_s [Phi_q(s) - cost(s)],  s = macroscopic 2-body statistics of the pair.
# Steps (REPORT2.md sec.1-2):
#  (a) rank-1 reduction: for a FIXED unit a in R^2 (u-basis of span(x,x')), Schur => (Wa)^T R (Wa) < a^T(L-B)a,
#      Wa/|Wa| Haar => cost >= phi(k_a,m_a) := f(clip(m_a/k_a - 1,0,1)), k_a=a^T(2-B)a, m_a=a^T M a=|Wa|^2.
#  (b) any minorant l(k,m) <= phi on D={0<=k<=KMAX, 0<=m<=RMAX*k}:  Phi-phi <= (Phi-l) + sup_D(l-phi), and
#      sup_s[Phi_q(s)-l(s)] = Psi^l(q) = exponent of E[pairs * exp(-n l(k_a,m_a))]: a Gaussian computation, since
#      k_a is linear in the 2-body block sums and m_a is the within-block (centred) quadratic form of the 2-body fields.
#  l(k,m) = phi* + g'(rho*) (m - rho* k)/k* - tau (k-k*)^2   (tangent at the plug-in point + concave quadratic in k).
# Plug-in Psi - cost(s*) is a LOWER bound of sup_s[Phi_q - cost] (s* feasible), Psi^l + eps an UPPER bound.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import trunc
from trunc import pair, core
f=lambda u: 0.5*(np.log1p(u)-u+u*u/2)
fp=lambda u: u*u/(2*(1+u))
KMAX=4.0; RMAX=4.0     # eta->0 limits of L+2+eta (sec.1.6-type deterministic bounds on T)

def g_of_rho(rho): return f(np.clip(rho-1,0,1))

def Lmat(p):
    L=np.zeros((6,8))
    for j in range(4): L[j,j]=1; L[j,4+j]=1
    L[4,0]=L[4,1]=1/2; L[4,4]=L[4,5]=1/p; L[5,2]=L[5,3]=1/2; L[5,6]=L[5,7]=1/p
    return L

class TiltProblem(pair.PairProblem):
    """Pair saddle with tilt exp(-n[beta*m_a + gam*k_a - tau*k_a^2]) (constant part handled outside)."""
    def __init__(self,q,e,c,p,a,beta,gam,tau,b=0.0):
        super().__init__(q,e,c,p,b)
        w=self.w; sg=self.sg; ss=np.array([1.0,-1.0])
        # k_a = 2|a|^2 - a^T B a,  B_{r1r2} = (S_{h,r1} + ss_r2 sg_r1 S_{h',r1})/(2 sqrt(c) sqrt(w_r1 w_r2)),  S = 2-body block sums/N
        th=np.zeros(4)   # coefficients on (S_{h+},S_{h-},S_{h'+},S_{h'-})
        for r1 in range(2):
            for r2 in range(2):
                co=-a[r1]*a[r2]/(2*np.sqrt(c)*np.sqrt(w[r1]*w[r2]))
                th[r1]+=co; th[2+r1]+=co*ss[r2]*sg[r1]
        self.theta=th; k0=2*(a@a)
        Ktot=np.zeros((8,8)); Ktot[:4,:4]=pair.Kblock(q,2,c); Ktot[4:,4:]=pair.Kblock(q,p,1-c)
        L=Lmat(p); G=L@Ktot@L.T; tt=np.concatenate([th,np.zeros(4)])
        cx=L@Ktot@tt; s2=tt@Ktot@tt-cx@np.linalg.solve(G,cx); hvec=np.linalg.solve(G,cx)
        self.sig2k=s2
        Ginv=np.linalg.inv(G)
        # macro(x) = -1/2 x^T Ginv x + sup_K[-gam K + tau K^2 - (K-Kbar)^2/(2 s2)], Kbar = k0 + h^T x
        A_=1/(2*s2)-tau; assert A_>0, "tau too large"
        c2=1/(4*A_*s2*s2)-1/(2*s2); c1=-gam/(2*A_*s2); c0=gam*gam/(4*A_)
        # c2*Kbar^2 + c1*Kbar + c0 with Kbar=k0+h.x
        P=Ginv-2*c2*np.outer(hvec,hvec); bvec=(2*c2*k0+c1)*hvec; cc=c2*k0*k0+c1*k0+c0
        ev=np.array([e,e]); Ptt=P[:4,:4]; Pte=P[:4,4:]; Pee=P[4:,4:]
        bt=bvec[:4]-Pte@ev; cst=cc+bvec[4:]@ev-0.5*ev@Pee@ev
        Cov=np.linalg.inv(Ptt); self.mean=Cov@bt; self.Lc=np.linalg.cholesky(Cov); self.const=cst+0.5*bt@Cov@bt
        # within-block: X = alpha*Y + beta_b*Y', Y=g2/sqrt(c)
        al=sum(a[r]/(2*np.sqrt(w[r])) for r in range(2))
        self.svec=[];self.r=np.zeros(2);self.Rinv=[];self.bconst=np.zeros(2)
        xi1=c+(1-c)*p/2; xq1=c*q+(1-c)*p*q**(p-1)/2
        for bb in range(2):
            be=sg[bb]*sum(a[r]*ss[r]/(2*np.sqrt(w[r])) for r in range(2))
            l2=np.array([al,be])/np.sqrt(c)
            C2=np.array([[c,sg[bb]*c*q],[sg[bb]*c*q,c]])
            Cy=np.array([[xi1,sg[bb]*xq1],[sg[bb]*xq1,xi1]])
            sx=l2@C2@l2; cv=C2@l2
            Cyb=Cy-2*beta*np.outer(cv,cv)/(1+2*beta*sx)
            sv=np.sqrt(np.diag(Cyb)); rr=Cyb[0,1]/(sv[0]*sv[1])
            self.svec.append(sv); self.r[bb]=rr; self.Rinv.append(np.linalg.inv(np.array([[1,rr],[rr,1]])))
            self.bconst[bb]=-0.5*np.log1p(2*beta*sx)
    def value_grad_hess(self,v):
        z=v[:4]; mus=[v[4:6],v[6:8]]; t=self.t_of(z)
        Gv=-0.5*z@z+self.const+self.w@self.bconst
        grad=np.zeros(8); H=np.zeros((8,8)); grad[:4]=-z; H[:4,:4]=-np.eye(4)
        for a in range(2):
            idx=[a,2+a]; w=self.w[a]; mu=mus[a]; sv=self.svec[a]
            ups=(t[idx]/w-self.b)/sv
            lp,g,Hl,_=pair.logPhi2_derivs(ups[0]+mu[0],ups[1]+mu[1],self.r[a])
            Gv+=w*(0.5*mu@self.Rinv[a]@mu+lp)
            Jt=self.Lc[idx,:]/sv[:,None]/w
            grad[:4]+=w*(Jt.T@g); mi=slice(4+2*a,6+2*a)
            grad[mi]=w*(self.Rinv[a]@mu+g)
            H[:4,:4]+=w*(Jt.T@Hl@Jt); H[:4,mi]+=w*(Jt.T@Hl); H[mi,:4]+=w*(Hl@Jt); H[mi,mi]=w*(self.Rinv[a]+Hl)
        return Gv,grad,H

def Psi_tilt(q,e,c,p,a,beta,gam,tau,v0):
    pr=TiltProblem(q,e,c,p,a,beta,gam,tau)
    v,Gv,it,nrm=pair.solve(pr,v0)
    return pair.LOG2+pair.Hbin(q)+Gv,v,nrm,pr

def plugin(q,e,c,p,v0=None):
    P,v,B,WW=trunc.mats(q,e,c,p,v0=v0)
    lw,Uw=np.linalg.eigh(WW); Mih=Uw@np.diag(lw**-0.5)@Uw.T
    n,E=np.linalg.eigh(Mih@(2*np.eye(2)-B)@Mih)
    a=Mih@E[:,0]; a=a/np.linalg.norm(a)          # generalized eigvec for n_1, unit
    k=a@(2*np.eye(2)-B)@a; m=a@WW@a
    return P,v,B,WW,n,a,k,m

def eps_minorant(phis,gp,rhos,ks,tau,nk=801,nr=1601):
    """numerical sup over D of l - phi (grid; certified separately in cert.py)."""
    K=np.linspace(1e-6,KMAX,nk)[:,None]; R=np.linspace(0,RMAX,nr)[None,:]
    l=phis+gp*K*(R-rhos)/ks-tau*(K-ks)**2
    return float(np.max(l-g_of_rho(R)))

def bound(q,e,c,p,v0=None,tau_fac=4.0,check=False):
    P,v,B,WW,n,a,k,m=plugin(q,e,c,p,v0)
    rho=m/k; u=np.clip(rho-1,0,1); phis=float(f(u)); gp=float(fp(u)) if 0<rho-1<1 else 0.0
    if phis==0.0:   # no cost at plug-in: use l=0  (Psi_Omega <= Psi)
        return dict(q=q,Psi=P,plug=P,up=P,eps=0.0,u=u,k=k,m=m,a=a,v=v,res=trunc.LASTNRM,tau=0.0,res2=0.0)
    beta=gp/k; gam_lin=-gp*rho/k
    tau=tau_fac*max(u**3/(8*k*k),1e-12)
    # adaptive: double tau until the grid sup of l-phi is <= 1e-3*phi* (cap region u>=1 needs larger tau)
    for _ in range(80):
        if eps_minorant(phis,gp,rho,k,tau,nk=201,nr=401)<=1e-3*phis: break
        tau*=2
    # l = phis + beta(m-m*) + gam_lin(k-k*) - tau(k-k*)^2 = c0 + beta m + gam k - tau k^2
    gam=gam_lin+2*tau*k; c0=phis-beta*m-gam_lin*k-tau*k*k
    Pl,vl,nrm,pr=Psi_tilt(q,e,c,p,a,beta,gam,tau,v.copy())
    up0=Pl-c0
    eps=eps_minorant(phis,gp,rho,k,tau)
    out=dict(q=q,Psi=P,plug=P-phis,up=up0+max(eps,0.0),eps=eps,u=u,k=k,m=m,a=a,v=v,res=trunc.LASTNRM,res2=nrm,tau=tau)
    if check:   # derivative checks: dPsi^l/dbeta = -m_a, dPsi^l/dgam = -k_a at zero tilt
        h=1e-6; z=np.zeros(1)
        P1,_,_,_=Psi_tilt(q,e,c,p,a,h,0,0,v.copy()); P2,_,_,_=Psi_tilt(q,e,c,p,a,-h,0,0,v.copy())
        P3,_,_,_=Psi_tilt(q,e,c,p,a,0,h,0,v.copy()); P4,_,_,_=Psi_tilt(q,e,c,p,a,0,-h,0,v.copy())
        P0,_,_,_=Psi_tilt(q,e,c,p,a,0,0,0,v.copy())
        out['chk']=(P0-P,-(P1-P2)/(2*h)-m,-(P3-P4)/(2*h)-k)
    return out

if __name__=="__main__":
    c=float(sys.argv[1]); p=int(sys.argv[2]); mode=sys.argv[3]
    from scipy.optimize import brentq
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
    es=[Et if float(x)<0 else float(x) for x in sys.argv[4:]]
    for e in es:
        S=pair.Sigma(e,c,p); D=float(core.spectral(e,c,p)[2])
        print(f"# c={c} p={p} e={e:.9f} D={D:+.4e} Sigma={S:.9f}",flush=True)
        if mode=="check":
            for q in (0.03,0.07,-0.05):
                r=bound(q,e,c,p,check=True); print(f"CHECK q={q:+.3f} Psi0-Psi={r['chk'][0]:+.2e} dbeta+m={r['chk'][1]:+.2e} dgam+k={r['chk'][2]:+.2e} eps={r['eps']:+.2e}",flush=True)
            continue
        qp=list(np.round(np.arange(0.005,0.9901,0.005),4)); qn=list(np.round(-np.arange(0.005,0.9901,0.005),4))
        rows=[]
        for qs in (qp,qn):
            v=None
            for q in qs:
                r=bound(q,e,c,p,v0=v); v=r['v']; rows.append(r)
        rows.sort(key=lambda r:r['q'])
        for r in rows:
            q=r['q']
            if abs(q)>0.2 and abs(round(q*100)-q*100)>1e-9: continue
            print(f"q={q:+.4f} tau={r['tau']:.2e} Psi-2S={r['Psi']-2*S:+.4e} plug-2S={r['plug']-2*S:+.4e} up-2S={r['up']-2*S:+.4e} up-plug={r['up']-r['plug']:+.3e} eps={r['eps']:+.2e} u={r['u']:.3e} res=({r['res']:.0e},{r['res2']:.0e})",flush=True)
        for r in rows: r['up']=min(r['up'],r['Psi'])   # l=0 is always admissible
        mx=max(rows,key=lambda r:r['up']-2*S); badl=[r['q'] for r in rows if r['up']-2*S>=0]
        bad=f"count={len(badl)}"+(f" range=[{min(badl)},{max(badl)}]" if badl else "")
        rel=max(((r['up']-r['plug'])/(r['Psi']-r['plug']) for r in rows if r['Psi']-r['plug']>0),default=0)
        print(f"SUMMARY e={e:.9f} max_q!=0(up-2S)={mx['up']-2*S:+.4e}@q={mx['q']} nonneg={bad} max(up-plug)/cost={rel:.4f} maxres={max(max(r['res'],r['res2']) for r in rows):.1e}",flush=True)
