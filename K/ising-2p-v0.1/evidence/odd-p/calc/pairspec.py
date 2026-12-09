# Spectral diagnostic of the pair saddle (A1): does the pair-Palm conditional 2-body matrix A have an outlier?
# Basis u_rho = 1_{B_rho}/sqrt(N w_rho); v_rho = A u_rho. B = U^T A U, W^TW = V^TV - B^2.
# Outlier (lambda>2) iff lambda_min(2I - B - W^TW) < 0  (m(2)=1, m'<0).  [calc: Palm-level, as in annealed 6(d)]
import sys, numpy as np; sys.path.insert(0,'../../second-moment/calc'); import pair
sys.path.insert(0,'../../annealed/calc'); import core
def diag(q,e,c,p,v0=None):
    P,v,nrm=pair.Psi(q,e,c,p,v0=v0)
    pr=pair.PairProblem(q,e,c,p); t=pr.t_of(v[:4]); s=pr.s
    Ktot=np.zeros((8,8)); Ktot[:4,:4]=pair.Kblock(q,2,c); Ktot[4:,4:]=pair.Kblock(q,p,1-c)
    L=np.zeros((6,8))
    for j in range(4): L[j,j]=1; L[j,4+j]=1
    L[4,0]=L[4,1]=1/2; L[4,4]=L[4,5]=1/p; L[5,2]=L[5,3]=1/2; L[5,6]=L[5,7]=1/p
    x=np.concatenate([t,[e,e]]); S2=(Ktot@L.T@np.linalg.solve(pr.G,x))[:4]   # E[S^{(2)} | x], order (h+,h-,h'+,h'-)
    xq=lambda k,ck,qq: ck*k*qq**(k-1)/2
    w=pr.w; sg=pr.sg; mY={}; M2={}
    for a in range(2):
        mu=v[4+2*a:6+2*a]; ups=(t[[a,2+a]]/w[a]-pr.b)/s
        _,g,H,_=pair.logPhi2_derivs(ups[0]+mu[0],ups[1]+mu[1],pr.r[a])
        R=np.array([[1,pr.r[a]],[pr.r[a],1]]); Stot=s*s*(R+R@H@R)          # centered total-field cov in block
        C2=np.array([[c,sg[a]*c*q],[sg[a]*c*q,c]])
        Cp=np.array([[xq(p,1-c,1),sg[a]*xq(p,1-c,q)],[sg[a]*xq(p,1-c,q),xq(p,1-c,1)]])
        Ci=np.linalg.inv(C2+Cp); A_=C2@Ci
        cov2=A_@Stot@A_.T+C2-A_@C2
        m2=np.array([S2[a],S2[2+a]])/w[a]
        Dm=np.diag([1.0,sg[a]])/np.sqrt(c)
        mY[a]=Dm@m2; M2[a]=Dm@(cov2+np.outer(m2,m2))@Dm      # moments of (Y,Y') in block a
    B=np.zeros((2,2)); G=np.zeros((2,2)); ss=[1.0,-1.0]
    for r1 in range(2):
        for r2 in range(2):
            B[r1,r2]=w[r1]*(mY[r1][0]+ss[r2]*mY[r1][1])/(2*np.sqrt(w[r1]*w[r2]))
            vec1=np.array([1,ss[r1]]); vec2=np.array([1,ss[r2]])
            G[r1,r2]=sum(w[b]*vec1@M2[b]@vec2 for b in range(2))/(4*np.sqrt(w[r1]*w[r2]))
    asym=B[0,1]-B[1,0]; B=(B+B.T)/2; WW=G-B@B
    Mm=2*np.eye(2)-B-WW; lmin=np.linalg.eigvalsh(Mm)[0]
    lam=None
    if lmin<0:
        f=lambda l: np.linalg.eigvalsh(l*np.eye(2)-B-(l-np.sqrt(l*l-4))/2*WW)[0]
        lo,hi=2.0,10.0
        for _ in range(200):
            mid=(lo+hi)/2
            if f(mid)<0: lo=mid
            else: hi=mid
        lam=lo
    return P,v,lmin,lam,asym
if __name__=="__main__":
    c=float(sys.argv[1]); p=int(sys.argv[2])
    from scipy.optimize import brentq
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
    for e in [float(x) for x in sys.argv[3:]] or [Et]:
        S=pair.Sigma(e,c,p); D=float(core.spectral(e,c,p)[2])
        print(f"# c={c} p={p} e={e:.9f} E_t={Et:.9f} D_single={D:+.4e}")
        v=None
        for q in np.round(np.arange(0,0.301,0.01),3):
            P,v,lmin,lam,asym=diag(q,e,c,p,v0=v)
            print(f"q={q:.3f} Psi-2Sig={P-2*S:+.3e} lmin(2-B-WW)={lmin:+.4e} outlier={'%.6f'%lam if lam else '-'} Basym={asym:.1e}",flush=True)
