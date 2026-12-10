# n-replica (n=2,3) annealed exponent for the Ising 2+p mixture, fixed energies.
# Generalizes ../../second-moment/calc/pair.py (Lemma P1 structure) to n replicas:
#   gauge x^1 = 1, site types tau in {+-1}^{n-1}, pattern s^tau = (1,tau), weight w_tau.
#   Block sums S^{(k)}_{a,tau}/N, Cov = d_{tt'} w s_a s_b xi_k'(q_ab) + w w' s_a s_b s'_a s'_b xi_k''(q_ab).
#   x = (T_{a,tau}, E_a), Gamma = L K L^T.  Within a block, centered fields iid N(0,C_tau), C_ab = s_a s_b xi'(q_ab).
# Phi_n(Q;e) = n log2 + H(w) - (n-1)log2 ... (entropy: log 2 + H(w) with H over 2^{n-1} types)
#            + sup_t inf_mu { -1/2 x^T Gamma^{-1} x + sum_tau w_tau [1/2 mu^T R^{-1} mu + log Phi_n(ups+mu; R_tau)] }
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import itertools, numpy as np, sys
from scipy.special import owens_t, ndtr
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import pair, core
LOG2=np.log(2.0); SQ2PI=np.sqrt(2*np.pi)
GLx,GLw=np.polynomial.legendre.leggauss(160)

def Phi2(h,k,r): return pair.Phi2(h,k,r)
def phi(x): return np.exp(-0.5*x*x)/SQ2PI
def phi2(h,k,r):
    sq=np.sqrt(1-r*r); return np.exp(-(h*h-2*r*h*k+k*k)/(2*(1-r*r)))/(2*np.pi*sq)

def Phi3(h,R):
    """P(X<=h), X~N(0,R), R correlation 3x3. Quadrature over x1 (pivot = argmax h)."""
    o=int(np.argmax(h)); idx=[o]+[i for i in range(3) if i!=o]
    h=np.asarray(h)[idx]; R=R[np.ix_(idx,idx)]
    r12,r13,r23=R[0,1],R[0,2],R[1,2]; s2=np.sqrt(1-r12**2); s3=np.sqrt(1-r13**2)
    rho=(r23-r12*r13)/(s2*s3)
    lo=min(-12.0,h[0]-1.0); z=0.5*(h[0]-lo)*GLx+0.5*(h[0]+lo); wq=0.5*(h[0]-lo)*GLw
    f=phi(z)*Phi2((h[1]-r12*z)/s2,(h[2]-r13*z)/s3,rho)
    return float(np.sum(wq*f))

def logPhi_derivs(h,R):
    """log P(X<=h) for n=2,3 with gradient and Hessian."""
    n=len(h)
    if n==2:
        lp,g,H,_=pair.logPhi2_derivs(h[0],h[1],R[0,1]); return lp,np.asarray(g,float),np.asarray(H,float)
    P=Phi3(h,R); F=np.zeros(3); FF=np.zeros((3,3))
    for a in range(3):
        b,c=[i for i in range(3) if i!=a]
        sb=np.sqrt(1-R[a,b]**2); sc=np.sqrt(1-R[a,c]**2)
        rho=(R[b,c]-R[a,b]*R[a,c])/(sb*sc)
        F[a]=phi(h[a])*Phi2((h[b]-R[a,b]*h[a])/sb,(h[c]-R[a,c]*h[a])/sc,rho)
    for a in range(3):
        for b in range(a+1,3):
            c=3-a-b
            Rab=np.array([[1,R[a,b]],[R[a,b],1]]); v=np.array([R[a,c],R[b,c]])
            coef=np.linalg.solve(Rab,v); m=coef@np.array([h[a],h[b]]); s=np.sqrt(1-coef@v)
            FF[a,b]=FF[b,a]=phi2(h[a],h[b],R[a,b])*ndtr((h[c]-m)/s)
    for a in range(3):
        FF[a,a]=-h[a]*F[a]-sum(R[a,b]*FF[a,b] for b in range(3) if b!=a)
    g=F/P; H=FF/P-np.outer(g,g)
    return np.log(P),g,H

class Rep:
    def __init__(self,Q,e,c,p,b=0.0):
        """Q: n x n overlap matrix (diag 1). e: scalar or length-n energies."""
        Q=np.asarray(Q,float); n=Q.shape[0]; self.n=n
        self.e=np.full(n,e) if np.isscalar(e) else np.asarray(e,float)
        self.c,self.p,self.b=c,p,b
        xi1=c+(1-c)*p/2; self.s=np.sqrt(xi1)
        f1=lambda k,ck,q: ck*k*q**(k-1)/2
        f2=lambda k,ck,q: ck*k*(k-1)*q**(k-2)/2
        types=[np.array((1,)+t,float) for t in itertools.product((1,-1),repeat=n-1)]
        w=[]
        for s in types:
            # w_tau = 2^{-(n-1)} sum over subsets? For n<=3 the moment formula:
            val=1.0
            for a in range(n):
                for bb in range(a+1,n): val+=s[a]*s[bb]*Q[a,bb]
            if n==3: pass
            w.append(val/2**(n-1))
        self.types=types; self.w=np.array(w); T=len(types)
        if np.any(self.w<=0): raise ValueError("infeasible overlaps")
        # block-sum index (a,tau) -> a*T+tau
        dimS=n*T
        def Kk(k,ck):
            K=np.zeros((dimS,dimS))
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
        Kt=np.zeros((2*dimS,2*dimS)); Kt[:dimS,:dimS]=Kk(2,c); Kt[dimS:,dimS:]=Kk(p,1-c)
        L=np.zeros((dimS+n,2*dimS))
        for j in range(dimS): L[j,j]=1; L[j,dimS+j]=1
        for a in range(n):
            for t in range(T): L[dimS+a,a*T+t]=1/2; L[dimS+a,dimS+a*T+t]=1/p
        G=L@Kt@L.T; self.G=G; self.dimS=dimS; self.T=T
        Gtt=G[:dimS,:dimS]; Gte=G[:dimS,dimS:]; Gee=G[dimS:,dimS:]
        Gi=np.linalg.inv(Gee); self.mean=Gte@Gi@self.e
        self.Lc=np.linalg.cholesky(Gtt-Gte@Gi@Gte.T)
        self.const=-0.5*self.e@Gi@self.e
        xq=lambda q: c*q+(1-c)*p*q**(p-1)/2
        self.R=[]; self.Rinv=[]
        for s in types:
            R=np.array([[1.0 if a==bb else s[a]*s[bb]*xq(Q[a,bb])/xi1 for bb in range(n)] for a in range(n)])
            self.R.append(R); self.Rinv.append(np.linalg.inv(R))
        self.ent=LOG2-np.sum(self.w*np.log(self.w))   # log 2 (gauge) + H(w)
    def vgh(self,v):
        n,T,dS=self.n,self.T,self.dimS
        z=v[:dS]; t=self.mean+self.Lc@z
        Gv=-0.5*z@z+self.const; N=dS+n*T
        grad=np.zeros(N); H=np.zeros((N,N)); grad[:dS]=-z; H[:dS,:dS]=-np.eye(dS)
        for tau in range(T):
            idx=[a*T+tau for a in range(n)]; w=self.w[tau]
            mi=slice(dS+n*tau,dS+n*tau+n); mu=v[mi]
            ups=(t[idx]/w-self.b)/self.s
            lp,g,Hl=logPhi_derivs(ups+mu,self.R[tau])
            Gv+=w*(0.5*mu@self.Rinv[tau]@mu+lp)
            Jt=self.Lc[idx,:]/self.s/w
            grad[:dS]+=w*(Jt.T@g); grad[mi]=w*(self.Rinv[tau]@mu+g)
            H[:dS,:dS]+=w*(Jt.T@Hl@Jt); H[:dS,mi]+=w*(Jt.T@Hl); H[mi,:dS]+=w*(Hl@Jt)
            H[mi,mi]=w*(self.Rinv[tau]+Hl)
        return Gv,grad,H

def solve(prob,v0,tol=1e-11,maxit=60):
    v=v0.copy()
    for it in range(maxit):
        Gv,g,H=prob.vgh(v); nrm=np.linalg.norm(g)
        if nrm<tol: return v,Gv,nrm
        step=np.linalg.solve(H,-g); lam=1.0
        while lam>1e-6:
            vn=v+lam*step
            try:
                _,gn,_=prob.vgh(vn)
                if np.all(np.isfinite(gn)) and np.linalg.norm(gn)<(1-1e-4*lam)*nrm: break
            except Exception: pass
            lam/=2
        v=vn
    Gv,g,H=prob.vgh(v); return v,Gv,np.linalg.norm(g)

def Phi(Q,e,c,p,b=0.0,v0=None):
    prob=Rep(Q,e,c,p,b)
    if v0 is None:
        r,mu=pair.init_q0(e if np.isscalar(e) else e[0],c,p,b)
        tt=np.concatenate([prob.w*r for a in range(prob.n)])
        z=np.linalg.solve(prob.Lc,tt-prob.mean)
        v0=np.concatenate([z,np.full(prob.n*prob.T,mu)])
    v,Gv,nrm=solve(prob,v0)
    return prob.ent+Gv,v,nrm
