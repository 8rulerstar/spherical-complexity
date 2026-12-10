# Truncated pair exponent Psi_Omega for Omega={lambda_max(A)<=2+delta}, delta->0, leading (plug-in) order.
# B, WW: 2x2 compression of the 2-body GOE A to span(x,x') and Gram of the off-block column W, at the
# unconstrained pair saddle (same construction as ../../odd-p/calc/pairspec.py diag(), copied, returns matrices).
# Rank-2 BBP cost [calc]: event W^T(2-G)^{-1}W < 2-B. W=Theta M^{1/2}, M=WW, Theta Haar 2-frame indep. of rows.
#   S=Theta^T R Theta < N := M^{-1/2}(2-B)M^{-1/2}; cost = sum_j f(1/n_j - 1) over eigenvalues n_j<1 of N,
#   f(u)=(log(1+u)-u+u^2/2)/2 (rank-1 cost, SK spectral PROOF S:43), u capped at 1 (f(1) lower bound).
# Psi_Omega^(0)(q) = Psi(q) - cost(q). Upper bound needs the O(u^4) re-optimisation term (see REPORT).
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
R=__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))
sys.path.insert(0,R+'/second-moment/calc'); sys.path.insert(0,R+'/annealed/calc')
import pair, core
f=lambda u: 0.5*(np.log1p(u)-u+u*u/2)
def mats(q,e,c,p,v0=None):
    P,v,nrm=pair.Psi(q,e,c,p,v0=v0)
    global LASTNRM; LASTNRM=nrm
    pr=pair.PairProblem(q,e,c,p); t=pr.t_of(v[:4]); s=pr.s
    Ktot=np.zeros((8,8)); Ktot[:4,:4]=pair.Kblock(q,2,c); Ktot[4:,4:]=pair.Kblock(q,p,1-c)
    L=np.zeros((6,8))
    for j in range(4): L[j,j]=1; L[j,4+j]=1
    L[4,0]=L[4,1]=1/2; L[4,4]=L[4,5]=1/p; L[5,2]=L[5,3]=1/2; L[5,6]=L[5,7]=1/p
    x=np.concatenate([t,[e,e]]); S2=(Ktot@L.T@np.linalg.solve(pr.G,x))[:4]
    xq=lambda k,ck,qq: ck*k*qq**(k-1)/2
    w=pr.w; sg=pr.sg; mY={}; M2={}
    for a in range(2):
        mu=v[4+2*a:6+2*a]; ups=(t[[a,2+a]]/w[a]-pr.b)/s
        _,g,H,_=pair.logPhi2_derivs(ups[0]+mu[0],ups[1]+mu[1],pr.r[a])
        Rm=np.array([[1,pr.r[a]],[pr.r[a],1]]); Stot=s*s*(Rm+Rm@H@Rm)
        C2=np.array([[c,sg[a]*c*q],[sg[a]*c*q,c]])
        Cp=np.array([[xq(p,1-c,1),sg[a]*xq(p,1-c,q)],[sg[a]*xq(p,1-c,q),xq(p,1-c,1)]])
        A_=C2@np.linalg.inv(C2+Cp)
        cov2=A_@Stot@A_.T+C2-A_@C2
        m2=np.array([S2[a],S2[2+a]])/w[a]
        Dm=np.diag([1.0,sg[a]])/np.sqrt(c)
        mY[a]=Dm@m2; M2[a]=Dm@(cov2+np.outer(m2,m2))@Dm
    B=np.zeros((2,2)); G=np.zeros((2,2)); ss=[1.0,-1.0]
    for r1 in range(2):
        for r2 in range(2):
            B[r1,r2]=w[r1]*(mY[r1][0]+ss[r2]*mY[r1][1])/(2*np.sqrt(w[r1]*w[r2]))
            vec1=np.array([1,ss[r1]]); vec2=np.array([1,ss[r2]])
            G[r1,r2]=sum(w[b]*vec1@M2[b]@vec2 for b in range(2))/(4*np.sqrt(w[r1]*w[r2]))
    B=(B+B.T)/2; WW=G-B@B
    return P,v,B,WW
def cost(B,WW):
    lw,Uw=np.linalg.eigh(WW); Mih=Uw@np.diag(lw**-0.5)@Uw.T
    n=np.linalg.eigvalsh(Mih@(2*np.eye(2)-B)@Mih)
    u=np.array([0.0 if nj>=1 else (1.0 if nj<=0.5 else 1/nj-1) for nj in n])
    return float(sum(f(uj) for uj in u)),n,u
def scan(e,c,p,qs_pos,qs_neg):
    S=pair.Sigma(e,c,p); out=[]
    for qs in (qs_pos,qs_neg):
        v=None
        for q in qs:
            P,v,B,WW=mats(q,e,c,p,v0=v); C,n,u=cost(B,WW)
            out.append((q,P-2*S,C,P-2*S-C,n,u,np.linalg.eigvalsh(WW),LASTNRM))
    return sorted(out,key=lambda r:r[0])
if __name__=="__main__":
    c=float(sys.argv[1]); p=int(sys.argv[2]); mode=sys.argv[3]
    from scipy.optimize import brentq
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
    es=[float(x) for x in sys.argv[4:]]
    es=[Et if x<0 else x for x in es]
    for e in es:
        D=float(core.spectral(e,c,p)[2])
        print(f"# c={c} p={p} e={e:.9f} E_t={Et:.9f} D={D:+.4e} Sigma={pair.Sigma(e,c,p):.9f}",flush=True)
        if mode=="full":
            qp=list(np.round(np.arange(0,0.9901,0.005),4)); qn=list(np.round(-np.arange(0.005,0.9901,0.005),4))
        else:
            qp=list(np.round(np.arange(0,0.1001,0.0025),5)); qn=list(np.round(-np.arange(0.0025,0.1001,0.0025),5))
        rows=scan(e,c,p,qp,qn)
        mxP=max((r for r in rows if r[0]!=0),key=lambda r:r[1]); mxO=max((r for r in rows if r[0]!=0),key=lambda r:r[3])
        for q,d,C,dO,n,u,lw,nr in rows:
            if mode=="full" and abs(q)>0.2 and abs(round(q*100)-q*100)>1e-9: continue
            print(f"q={q:+.4f} Psi-2S={d:+.4e} cost={C:.4e} PsiO-2S={dO:+.4e} n=({n[0]:.6f},{n[1]:.6f}) u=({u[0]:.3e},{u[1]:.3e}) eigWW=({lw[0]:.4f},{lw[1]:.4f}) res={nr:.1e}",flush=True)
        th=max((r[1]/r[2] for r in rows if r[0]!=0 and r[2]>0 and r[1]>0),default=0.0)
        bad=[r[0] for r in rows if r[0]!=0 and r[3]>=0]; maxres=max(r[7] for r in rows)
        sm=[r for r in rows if 0<abs(r[0])<=0.0101]
        print("SMALLQ "+" ".join(f"q={r[0]:+.4f}:(Psi-2S)/q^3={r[1]/r[0]**3:+.5f},u/|q|={r[5][0]/abs(r[0]):.5f},cost/|q|^3={r[2]/abs(r[0])**3:.5f}" for r in sm),flush=True)
        print(f"SUMMARY e={e:.9f} theta_min=max(Psi-2S)/cost={th:.4f} nonneg_PsiO_q!=0={bad} maxres={maxres:.1e}",flush=True)
        print(f"SUMMARY e={e:.9f} max_q!=0(Psi-2S)={mxP[1]:+.4e}@q={mxP[0]} max_q!=0(PsiO-2S)={mxO[3]:+.4e}@q={mxO[0]}",flush=True)
