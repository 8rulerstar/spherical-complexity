# Lemma K' interval certificate, (c,p)=(0.9,3), b=0: corner K and the 787 gap boxes, q in (0,Q], e in [E_A, E_t).
#
#   Psi_Omega(q;e) <= Psi^{l_q}(q;e) + eps(l_q),  eps(l_q)=0 (C-NEAR-1-v3 4.2 with u*=A0 q, k*=k0(e)=2-ybar(e)),
#   Psi^{l_q} <= UB(q) := ct3.UB (strong-concavity upper bound, cert.py Psi_up) at the trial point (t0(q),mu0(q)),
#   t0(q),mu0(q) = certify-even path zeta0+q zeta1+q^2 zeta2, mu0+q mu1+q^2 mu2 mapped to block sums by model.pair_upper.
#   UB(q) - 2Sigma(e) = a2 q^2 + a3 q^3 + ... + a_n q^n + R q^{n+1}  (univariate Taylor model tm.TM on [0,Q], per tau-box).
#   a0 = 2Sigma and a1 = 0 analytically; a2 <= A2 := min(computed a2, -1/2 d_lo B_lo), B = kappa - A0^2/(2-ybar)  (NOTES.md 8.3).
#   Pass on a tau-box:  A2 <= 0  and  a3 + a4 X + ... + R X^{n-2} < 0 on X=[0,Q]  (then UB-2Sigma < 0 for 0<q<=Q).
# Reuses the read-only package code (certify-even model/tm/iv, odd-p-trunc ct3 helpers); the UB body is ct3.UB
# with jets replaced by Taylor models (marked "TM:" below).  Nothing in the package is modified.
# usage: python3 kTM.py E_A TW Q NORD   (tau-box width TW, from tau(E_A) to the upper bracket of tau_t)
import os,sys,time
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
PKG='<evidence>/odd-p-trunc/calc/cont'
sys.path.insert(0,PKG)
import m3, numpy as np, iv, pair, joint
from m3 import model
from iv import IV
from tm import TM
from cf3_helpers import tau_of_e
import ct3
c,p=0.9,3
C=model.C; OMC=1.0-C
t00=time.time()
def log(*a): print(*a,flush=True)
E_A=float(sys.argv[1]); TW=float(sys.argv[2]); QQ=float(sys.argv[3]); NORD=int(sys.argv[4])
A0=float(os.environ.get('A0','0.7281'))      # fixed slope (float, exact binary value used everywhere)
NC=int(os.environ.get('NC','8'))
log(f"# kTM: c=0.9 p=3 b=0, E_A={E_A!r}, tau width {TW}, Q={QQ}, TM order {NORD}, A0={A0!r}, cells {NC}")
log(f"# cmd: {' '.join(sys.argv)}  (A0={A0}, NC={NC})")
assert A0*QQ<=0.15

# ---- generic helpers on TM (ct3 versions use jets) ----
def rng(x): return x.range() if isinstance(x,TM) else x
def jinv_pre(A):                                   # TM: midpoint from the q^0 coefficient
    n=len(A); nb=A[0][0].a[0].lo.shape[0]
    Mid=np.zeros((nb,n,n))
    for i in range(n):
        for j in range(n): Mid[:,i,j]=0.5*(A[i][j].a[0].lo+A[i][j].a[0].hi)
    Mid=np.where(np.isfinite(Mid),Mid,0.0)
    Y=np.linalg.inv(Mid)
    YA=[[sum((A[k][j]*IV(Y[:,i,k]) for k in range(1,n)),A[0][j]*IV(Y[:,i,0])) for j in range(n)] for i in range(n)]
    Bi=ct3.jinv(YA)
    return [[sum((Bi[i][k]*IV(Y[:,k,j]) for k in range(1,n)),Bi[i][0]*IV(Y[:,0,j])) for j in range(n)] for i in range(n)]
def posdef_range(A):
    n=len(A); Lm=[[None]*n for _ in range(n)]; ok=np.ones(rng(A[0][0]).lo.shape,bool)
    for j in range(n):
        s=rng(A[j][j])
        for k in range(j): s=s-Lm[j][k].sqr()
        ok&=s.lo>0
        s=IV(np.where(ok,s.lo,1.0),np.where(ok,s.hi,1.0))
        Lm[j][j]=iv.sqrt(s)
        for i in range(j+1,n):
            t=rng(A[i][j])
            for k in range(j): t=t-Lm[i][k]*Lm[j][k]
            Lm[i][j]=t/Lm[j][j]
    return ok

def UB(Q,E,t0,mu0,beta,gam,tau,c0):
    """ct3.UB with direction a=e_+=(1,0); TM: beta,gam,tau,c0,t0(4),mu0(4) are Taylor models in q, E an interval."""
    Z=Q*0.0; n=E.lo.shape[0]
    w=[(1.0+Q)*0.5,(1.0-Q)*0.5]; sgn=[1.0,-1.0]; ss=[1.0,-1.0]
    K2=ct3.Kjet(Q,2,C); Kp=ct3.Kjet(Q,p,OMC)
    Kt=[[Z for _ in range(8)] for _ in range(8)]
    for i in range(4):
        for j in range(4): Kt[i][j]=K2[i][j]; Kt[4+i][4+j]=Kp[i][j]
    def Lrow(i,v):
        if i<4: return v[i]+v[4+i]
        if i==4: return (v[0]+v[1])*0.5+(v[4]+v[5])/float(p)
        return (v[2]+v[3])*0.5+(v[6]+v[7])/float(p)
    KLt=[[Lrow(j,Kt[r]) for j in range(6)] for r in range(8)]
    G=[[Lrow(i,[KLt[r][j] for r in range(8)]) for j in range(6)] for i in range(6)]
    Gi=jinv_pre(G)
    sc=iv.sqrt(C); sw=[x.sqrt() for x in w]
    co=(sw[0]*sw[0]*sc*2.0).recip()*(-1.0)            # a=(1,0): only r1=r2=0
    th=[co,Z,co*(ss[0]*sgn[0]),Z]
    Lk=2.0                                            # k = L|a|^2 - ... , L=2
    tt=th+[Z]*4
    Ktt=[sum((Kt[i][j]*tt[j] for j in range(1,8)),Kt[i][0]*tt[0]) for i in range(8)]
    cx=[Lrow(i,Ktt) for i in range(6)]
    hv=[sum((Gi[i][j]*cx[j] for j in range(1,6)),Gi[i][0]*cx[0]) for i in range(6)]
    s2=sum((tt[i]*Ktt[i] for i in range(1,8)),tt[0]*Ktt[0])-sum((cx[i]*hv[i] for i in range(1,6)),cx[0]*hv[0])
    Dn=1.0-s2*tau*2.0
    okA=(rng(Dn).lo>0)&(rng(s2).lo>0)
    Dr=Dn.recip(); c2=Dr*tau; c1=-(Dr*gam); cc0=Dr*s2*gam.sqr()*0.5
    Pm=[[Gi[i][j]-c2*hv[i]*hv[j]*2.0 for j in range(6)] for i in range(6)]
    bco=c2*(Lk*2.0)+c1
    bv=[bco*hv[i] for i in range(6)]; cc=c2*(Lk*Lk)+c1*Lk+cc0
    x0=list(t0)+[Z+E,Z+E]
    Px=[sum((Pm[i][j]*x0[j] for j in range(1,6)),Pm[i][0]*x0[0]) for i in range(6)]
    macro=-sum((x0[i]*Px[i] for i in range(1,6)),x0[0]*Px[0])*0.5+sum((bv[i]*x0[i] for i in range(1,6)),bv[0]*x0[0])+cc
    grad=[bv[i]-Px[i] for i in range(4)]
    Ptt=[r[:4] for r in Pm[:4]]
    okP=posdef_range(Ptt)
    Pinv=jinv_pre(Ptt)
    xi1=C+OMC*(p/2.0); xq1=Q*C+ct3.jpow(Q,p-1)*(OMC*(p/2.0))
    al=sw[0].recip()*0.5
    blk=Z; bconst=Z; okD=np.ones(n,bool)
    for b in range(2):
        be=sw[0].recip()*(0.5*ss[0]*sgn[b])
        l2=[al/sc,be/sc]
        C2=[[Z+C,Q*C*sgn[b]],[Q*C*sgn[b],Z+C]]
        cv=[C2[i][0]*l2[0]+C2[i][1]*l2[1] for i in range(2)]
        sx=l2[0]*cv[0]+l2[1]*cv[1]
        Cy=[[Z+xi1,xq1*sgn[b]],[xq1*sgn[b],Z+xi1]]
        den=sx*beta*2.0+1.0
        okD&=rng(den).lo>0
        Cyb=[[Cy[i][j]-cv[i]*cv[j]*beta*2.0/den for j in range(2)] for i in range(2)]
        sv=[Cyb[0][0].sqrt(),Cyb[1][1].sqrt()]; rr=Cyb[0][1]/(sv[0]*sv[1])
        bconst=bconst-w[b]*den.log()*0.5
        idx=[b,2+b]
        h=x0[idx[0]]/w[b]/sv[0]+mu0[2*b]; k=x0[idx[1]]/w[b]/sv[1]+mu0[2*b+1]
        P2=TM.Phi2(h,k,rr); Fh,Fk=TM.Phi2_grad(h,k,rr)
        m1=mu0[2*b]; m2=mu0[2*b+1]
        quad=(rr*(m1*m2)*(-2.0)+(m1.sqr()+m2.sqr()))/((1.0-rr.sqr())*2.0)
        blk=blk+w[b]*(quad+P2.log())
        grad[idx[0]]=grad[idx[0]]+Fh/P2/sv[0]; grad[idx[1]]=grad[idx[1]]+Fk/P2/sv[1]
    PG=[sum((Pinv[i][j]*grad[j] for j in range(1,4)),Pinv[i][0]*grad[0]) for i in range(4)]
    corr=sum((grad[i]*PG[i] for i in range(1,4)),grad[0]*PG[0])*0.5
    H=-(w[0]*w[0].log()+w[1]*w[1].log())
    val=H+macro+blk+bconst+corr-c0+model.LOG2
    return val,okA&okP&okD

