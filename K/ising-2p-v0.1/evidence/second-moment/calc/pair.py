# Pair (two-configuration) exponent for the Ising 2+p mixture, fixed energies e=e'.
# Model as in ../../annealed/PROOF.md sec.1: xi(q) = (c q^2 + (1-c) q^p)/2, local maxima h_i >= b.
#
# Psi(q;e) = log2 + H((1+q)/2) + sup_t inf_mu G(t,mu),
#   t = (t_{h+}, t_{h-}, t_{h'+}, t_{h'-}) = block sums / N of the total fields,
#   G = -1/2 x^T Gamma^{-1} x + sum_rho w_rho [ 1/2 mu_rho^T R_rho^{-1} mu_rho + log Phi2(v_rho + mu_rho; r_rho) ],
#   x = (t, e, e), v_rho = (t_rho / w_rho - b)/s, s = sqrt(xi'(1)), r_rho = sigma_rho xi'(q)/xi'(1).
# See ../PROOF.md sec.1-2 for the derivation.
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.special import owens_t, ndtr, log_ndtr
LOG2=np.log(2.0); SQ2PI=np.sqrt(2*np.pi)

def xi_k(k, ck):            # ck = c for k=2, (1-c) for k=p ; xi_k(q)=ck q^k/2
    f  = lambda q: ck*q**k/2
    f1 = lambda q: ck*k*q**(k-1)/2
    f2 = lambda q: ck*k*(k-1)*q**(k-2)/2
    return f,f1,f2

def Kblock(q, k, ck):
    """4x4 limiting covariance/N of block sums (h+,h-,h'+,h'-) of component k."""
    _,f1,f2=xi_k(k,ck)
    w=np.array([(1+q)/2,(1-q)/2]); sg=np.array([1.0,-1.0])
    K=np.zeros((4,4))
    for a in range(2):
        for bb in range(2):
            hh = (w[a] if a==bb else 0)*f1(1.0) + w[a]*w[bb]*f2(1.0)
            hp = (sg[a]*w[a]*f1(q) if a==bb else 0) + sg[a]*sg[bb]*w[a]*w[bb]*f2(q)
            K[a,bb]=hh; K[2+a,2+bb]=hh; K[a,2+bb]=hp; K[2+bb,a]=hp
    return K

def Gamma(q, c, p):
    """6x6 limiting covariance/N of x=(t_{h+},t_{h-},t_{h'+},t_{h'-},E,E')."""
    Ktot=np.zeros((8,8)); Ktot[:4,:4]=Kblock(q,2,c); Ktot[4:,4:]=Kblock(q,p,1-c)
    L=np.zeros((6,8))
    for j in range(4): L[j,j]=1; L[j,4+j]=1
    L[4,0]=L[4,1]=1/2; L[4,4]=L[4,5]=1/p
    L[5,2]=L[5,3]=1/2; L[5,6]=L[5,7]=1/p
    return L@Ktot@L.T

def Phi2(h,k,r):
    """P(X<=h, Y<=k), corr r, |r|<1. Owen's T formula (Owen 1956)."""
    h=np.asarray(h,float); k=np.asarray(k,float)
    sq=np.sqrt(1-r*r)
    hh=np.where(np.abs(h)<1e-300,1e-300,h); kk=np.where(np.abs(k)<1e-300,1e-300,k)
    ah=(kk-r*hh)/(hh*sq); ak=(hh-r*kk)/(kk*sq)
    beta=np.where(hh*kk<0,0.5,0.0)
    return 0.5*ndtr(hh)+0.5*ndtr(kk)-owens_t(hh,ah)-owens_t(kk,ak)-beta

def logPhi2_derivs(h,k,r):
    """log Phi2 and its gradient, Hessian in (h,k)."""
    sq=np.sqrt(1-r*r)
    P=Phi2(h,k,r)
    ph=np.exp(-h*h/2)/SQ2PI; pk=np.exp(-k*k/2)/SQ2PI
    zh=(k-r*h)/sq; zk=(h-r*k)/sq
    Fh=ph*ndtr(zh); Fk=pk*ndtr(zk)
    dens=np.exp(-(h*h-2*r*h*k+k*k)/(2*(1-r*r)))/(2*np.pi*sq)
    Fhh=-h*Fh - r*dens; Fkk=-k*Fk - r*dens; Fhk=dens
    g=np.array([Fh,Fk])/P
    H=np.array([[Fhh,Fhk],[Fhk,Fkk]])/P - np.outer(g,g)
    return np.log(P), g, H, dens/P

class PairProblem:
    def __init__(self, q, e, c, p, b=0.0):
        self.q,self.e,self.c,self.p,self.b=q,e,c,p,b
        xi1=c+(1-c)*p/2; self.s=np.sqrt(xi1)
        xq1=c*q+(1-c)*p*q**(p-1)/2
        self.w=np.array([(1+q)/2,(1-q)/2]); self.sg=np.array([1.0,-1.0])
        self.r=self.sg*xq1/xi1
        G=Gamma(q,c,p); self.G=G
        Gtt=G[:4,:4]; Gte=G[:4,4:]; Gee=G[4:,4:]
        ev=np.array([e,e]); Gee_inv=np.linalg.inv(Gee)
        self.mean=Gte@Gee_inv@ev
        Cond=Gtt-Gte@Gee_inv@Gte.T
        self.Lc=np.linalg.cholesky(Cond)
        self.const=-0.5*ev@Gee_inv@ev
        self.Rinv=[np.linalg.inv(np.array([[1,rr],[rr,1]])) for rr in self.r]
    def t_of(self,z): return self.mean+self.Lc@z
    def value_grad_hess(self, v):
        """v=(z[4], mu+[2], mu-[2]). Returns G, grad(8), Hess(8x8)."""
        z=v[:4]; mus=[v[4:6],v[6:8]]
        t=self.t_of(z)
        Gv=-0.5*z@z+self.const
        grad=np.zeros(8); H=np.zeros((8,8))
        grad[:4]=-z; H[:4,:4]=-np.eye(4)
        for a in range(2):
            idx=[a,2+a]                      # (h,h') block-a components of t
            w=self.w[a]; mu=mus[a]
            ups=(t[idx]/w-self.b)/self.s
            lp,g,Hl,_=logPhi2_derivs(ups[0]+mu[0],ups[1]+mu[1],self.r[a])
            Gv+=w*(0.5*mu@self.Rinv[a]@mu+lp)
            # d/dt_idx = w * g /(w s) = g/s ; chain to z via Lc rows idx
            Jt=self.Lc[idx,:]/self.s/w      # d ups / dz  (2x4)
            grad[:4]+=w*(Jt.T@g)
            mi=slice(4+2*a,6+2*a)
            grad[mi]=w*(self.Rinv[a]@mu+g)
            H[:4,:4]+=w*(Jt.T@Hl@Jt)
            H[:4,mi]+=w*(Jt.T@Hl); H[mi,:4]+=w*(Hl@Jt)
            H[mi,mi]=w*(self.Rinv[a]+Hl)
        return Gv,grad,H

def solve(prob, v0, tol=1e-12, maxit=100):
    v=v0.copy()
    for it in range(maxit):
        Gv,g,H=prob.value_grad_hess(v)
        nrm=np.linalg.norm(g)
        if nrm<tol: return v,Gv,it,nrm
        step=np.linalg.solve(H,-g)
        lam=1.0
        while lam>1e-6:
            vn=v+lam*step
            try:
                _,gn,_=prob.value_grad_hess(vn)
                if np.all(np.isfinite(gn)) and np.linalg.norm(gn)<(1-1e-4*lam)*nrm: break
            except Exception: pass
            lam/=2
        v=vn
    Gv,g,H=prob.value_grad_hess(v)
    return v,Gv,maxit,np.linalg.norm(g)

def Hbin(q):
    w=np.array([(1+q)/2,(1-q)/2]); w=w[w>0]; return -np.sum(w*np.log(w))

def init_q0(e,c,p,b=0.0):
    """Initial point from the one-configuration saddle (exact at q=0)."""
    import sys; sys.path.insert(0,os.path.join(os.path.dirname(__file__),'../../annealed/calc'))
    import core
    y2,_=core.opt_y2(e,c,p,b); yp=e-y2; r=2*y2+p*yp
    xi1=c+(1-c)*p/2; u=(r-b)/np.sqrt(xi1)
    # 1D saddle mu=-mills(t), t+mills(t)=u
    t=core.bisect_dec(lambda tt: -(tt+core.mills(tt)-u), -30.0, u+1.0)
    mu=-core.mills(t)
    return r, mu

def Psi(q,e,c,p,b=0.0,v0=None):
    prob=PairProblem(q,e,c,p,b)
    if v0 is None:
        r,mu=init_q0(e,c,p,b)
        tt=np.array([prob.w[0]*r,prob.w[1]*r,prob.w[0]*r,prob.w[1]*r])
        z=np.linalg.solve(prob.Lc,tt-prob.mean)
        v0=np.concatenate([z,[mu,mu,mu,mu]])
    v,Gv,it,nrm=solve(prob,v0)
    return LOG2+Hbin(q)+Gv, v, nrm

def Sigma(e,c,p,b=0.0):
    import sys; sys.path.insert(0,os.path.join(os.path.dirname(__file__),'../../annealed/calc'))
    import core
    return float(core.Sigma(e,c,p,b))

def scan_q(e,c,p,b=0.0,qmax=0.99,dq=0.01):
    """Continuation from q=0 in both directions. Returns arrays q, Psi-2Sigma, residual."""
    S=Sigma(e,c,p,b)
    P0,v0,n0=Psi(0.0,e,c,p,b)
    out={0.0:(P0-2*S,n0)}
    for sgn in (1,-1):
        v=v0.copy(); q=0.0
        while True:
            q=round(q+sgn*dq,10)
            if abs(q)>qmax+1e-12: break
            P,v,n=Psi(q,e,c,p,b,v0=v)
            out[q]=(P-2*S,n)
    qs=np.array(sorted(out)); d=np.array([out[x][0] for x in qs]); res=np.array([out[x][1] for x in qs])
    return qs,d,res,S
