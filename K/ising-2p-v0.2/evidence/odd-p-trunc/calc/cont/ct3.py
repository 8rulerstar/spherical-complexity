# Continuous (q,e)-box certificate of the TRUNCATED pair condition, (c,p)=(0.9,3):
#   Psi_Omega(q;e) <= Psi^l(q;e) + eps(l) < 2 Sigma(e)   for all (q,e) in a box,
# with the minorant l (a, beta, gam, tau, c0) FIXED on the box (any l<=phi+eps on D is admissible, REPORT2.md 2.1),
# so eps(l) = sup_D(l-phi) does not depend on (q,e) and is certified once per tilt by cert.eps_cert (exact rationals).
# Psi^l <= log2+H(w)+G(t0,mu0)+1/2 grad^T Ptt^{-1} grad - c0 (cert.py Psi_up, strong concavity, Ptt>0 checked on the box),
# here evaluated with 2-variable order-2 interval jets (certify-even jet.py) and the 2nd-order Taylor form
#   M(box) >= M(c) + grad M(c).d + sum_{|a|=2} [d^a M/a!](box) d^a,   M = 2 Sigma_low(e) - UB(q,e) - eps.
# If the plug-in cost is 0 (or the dual bound is not better) the untilted bound (beta=gam=tau=c0=0, eps=0) is used.
# usage: python ct3.py E_LO E_HI NSTRIP Q_LO Q_HI RATIO tag    (q-cells geometric with ratio RATIO)
import os,sys,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import m3
import numpy as np, iv, pair, core
from m3 import model
from iv import IV
from jet import Jet
from tm2 import TM2
def rng(x): return x.range() if isinstance(x,TM2) else x.c[0]
import joint, cert
from fractions import Fraction as F
c,p=0.9,3
C=model.C; OMC=1.0-C
t00=time.time()
def log(*a): print(*a,flush=True)
def jz(n): return Jet.const(IV(np.zeros(n)),2,2)
def jmm(A,B):
    n=len(A); m=len(B[0]); kk=len(B)
    return [[sum((A[i][l]*B[l][j] for l in range(1,kk)),A[i][0]*B[0][j]) for j in range(m)] for i in range(n)]
def jinv(A):
    n=len(A); one=lambda: A[0][0]*0.0+1.0; zero=lambda: A[0][0]*0.0
    M=[list(A[i])+[one() if i==j else zero() for j in range(n)] for i in range(n)]
    for col in range(n):
        pinv=1.0/M[col][col]; M[col]=[x*pinv for x in M[col]]
        for r in range(n):
            if r!=col:
                f=M[r][col]; M[r]=[M[r][j]-f*M[col][j] for j in range(2*n)]
    return [row[n:] for row in M]
def jinv_pre(A):
    """preconditioned inverse: Y ~ inv(mid A) (float, per box, any Y is valid), A^{-1} = (Y A)^{-1} Y, Gauss-Jordan on Y A ~ I."""
    n=len(A); nb=A[0][0].c[0].lo.shape[0]
    Mid=np.zeros((nb,n,n))
    for i in range(n):
        for j in range(n): Mid[:,i,j]=0.5*(A[i][j].c[0].lo+A[i][j].c[0].hi)
    Mid=np.where(np.isfinite(Mid),Mid,0.0)+1e-300*np.eye(n)
    try: Y=np.linalg.inv(Mid)
    except np.linalg.LinAlgError: Y=np.linalg.pinv(Mid)
    YA=[[sum((A[k][j]*IV(Y[:,i,k]) for k in range(1,n)),A[0][j]*IV(Y[:,i,0])) for j in range(n)] for i in range(n)]
    Bi=jinv(YA)
    return [[sum((Bi[i][k]*IV(Y[:,k,j]) for k in range(1,n)),Bi[i][0]*IV(Y[:,0,j])) for j in range(n)] for i in range(n)]
def posdef_range(A):
    """interval Cholesky on the range enclosures (coefficient 0): True where every matrix in the box is PD."""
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
def jpow(Q,n):
    r=Q
    for _ in range(n-1): r=r*Q
    return r
def Kjet(Q,k,ck):
    w=[(1.0+Q)*0.5,(1.0-Q)*0.5]; sg=[1.0,-1.0]
    f11=ck*(k/2.0); f21=ck*(k*(k-1)/2.0)
    f1q=jpow(Q,k-1)*(ck*(k/2.0))
    f2q=jpow(Q,k-2)*(ck*(k*(k-1)/2.0)) if k>2 else Q*0.0+ck*(k*(k-1)/2.0)
    K=[[None]*4 for _ in range(4)]
    for a in range(2):
        for b in range(2):
            hh=w[a]*w[b]*f21+((w[a]*f11) if a==b else 0.0)
            hp=w[a]*w[b]*f2q*(sg[a]*sg[b])+((w[a]*f1q*sg[a]) if a==b else 0.0)
            K[a][b]=hh; K[2+a][2+b]=hh; K[a][2+b]=hp; K[2+b][a]=hp
    return K
def UB(Q,E,P):
    """jet of the tilted upper bound; P: dict of per-box float arrays a(2),beta,gam,tau,c0,t0(4),mu0(4)."""
    n=len(P['beta']); Z=Q*0.0
    w=[(1.0+Q)*0.5,(1.0-Q)*0.5]; sgn=[1.0,-1.0]; ss=[1.0,-1.0]
    K2=Kjet(Q,2,C); Kp=Kjet(Q,p,OMC)
    Kt=[[Z for _ in range(8)] for _ in range(8)]
    for i in range(4):
        for j in range(4): Kt[i][j]=K2[i][j]; Kt[4+i][4+j]=Kp[i][j]
    # L (6x8): rows 0-3: e_j + e_{4+j}; row4: (x0+x1)/2+(x4+x5)/p; row5: (x2+x3)/2+(x6+x7)/p.  G = L Kt L^T
    def Lrow(i,v):   # (L v)_i for a list v of 8 jets
        if i<4: return v[i]+v[4+i]
        if i==4: return (v[0]+v[1])*0.5+(v[4]+v[5])/float(p)
        return (v[2]+v[3])*0.5+(v[6]+v[7])/float(p)
    KLt=[[Lrow(j,Kt[r]) for j in range(6)] for r in range(8)]          # (Kt L^T)[r][j] (Kt symmetric)
    G=[[Lrow(i,[KLt[r][j] for r in range(8)]) for j in range(6)] for i in range(6)]
    Gi=jinv_pre(G)
    a=[P['a'][:,0],P['a'][:,1]]
    sc=iv.sqrt(C); sw=[x.sqrt() for x in w]
    th=[Z,Z,Z,Z]
    for r1 in range(2):
        for r2 in range(2):
            co=(sw[r1]*sw[r2]*sc*2.0).recip()*(-(IV(a[r1])*IV(a[r2])))
            th[r1]=th[r1]+co; th[2+r1]=th[2+r1]+co*(ss[r2]*sgn[r1])
    k0=(IV(a[0]).sqr()+IV(a[1]).sqr())*2.0
    tt=th+[Z]*4
    Ktt=[sum((Kt[i][j]*tt[j] for j in range(1,8)),Kt[i][0]*tt[0]) for i in range(8)]
    cx=[Lrow(i,Ktt) for i in range(6)]
    hv=[sum((Gi[i][j]*cx[j] for j in range(1,6)),Gi[i][0]*cx[0]) for i in range(6)]
    s2=sum((tt[i]*Ktt[i] for i in range(1,8)),tt[0]*Ktt[0])-sum((cx[i]*hv[i] for i in range(1,6)),cx[0]*hv[0])
    beta=IV(P['beta']); gam=IV(P['gam']); tau=IV(P['tau'])
    # A_=1/(2 s2)-tau>0  <=>  Dn:=1-2 tau s2>0 (s2>0);  c2=1/(4A_s2^2)-1/(2s2)=tau/Dn, c1=-gam/(2A_s2)=-gam/Dn, cc0=gam^2/(4A_)=gam^2 s2/(2Dn)
    Dn=1.0-s2*tau*2.0
    okA=(rng(Dn).lo>0)&(rng(s2).lo>0)
    Dr=Dn.recip(); c2=Dr*tau; c1=-(Dr*gam); cc0=Dr*s2*gam.sqr()*0.5
    Pm=[[Gi[i][j]-c2*hv[i]*hv[j]*2.0 for j in range(6)] for i in range(6)]
    bco=c2*k0*2.0+c1
    bv=[bco*hv[i] for i in range(6)]; cc=c2*k0.sqr()+c1*k0+cc0
    x0=[Z+IV(P['t0'][:,i]) for i in range(4)]+[E,E]
    Px=[sum((Pm[i][j]*x0[j] for j in range(1,6)),Pm[i][0]*x0[0]) for i in range(6)]
    macro=-sum((x0[i]*Px[i] for i in range(1,6)),x0[0]*Px[0])*0.5+sum((bv[i]*x0[i] for i in range(1,6)),bv[0]*x0[0])+cc
    grad=[bv[i]-Px[i] for i in range(4)]
    Ptt=[r[:4] for r in Pm[:4]]
    okP=posdef_range(Ptt)
    Pinv=jinv_pre(Ptt)
    xi1=C+OMC*(p/2.0); xq1=Q*C+jpow(Q,p-1)*(OMC*(p/2.0))
    al=sw[0].recip()*IV(a[0]*0.5)+sw[1].recip()*IV(a[1]*0.5)
    blk=Z; bconst=Z; okD=np.ones(n,bool)
    for b in range(2):
        be=sw[0].recip()*IV(a[0]*0.5*ss[0]*sgn[b])+sw[1].recip()*IV(a[1]*0.5*ss[1]*sgn[b])
        l2=[al/sc,be/sc]
        C2=[[Z+C,C*Q*sgn[b]],[C*Q*sgn[b],Z+C]]
        cv=[C2[i][0]*l2[0]+C2[i][1]*l2[1] for i in range(2)]
        sx=l2[0]*cv[0]+l2[1]*cv[1]
        Cy=[[Z+xi1,xq1*sgn[b]],[xq1*sgn[b],Z+xi1]]
        den=sx*beta*2.0+1.0
        okD&=rng(den).lo>0
        Cyb=[[Cy[i][j]-cv[i]*cv[j]*beta*2.0/den for j in range(2)] for i in range(2)]
        sv=[Cyb[0][0].sqrt(),Cyb[1][1].sqrt()]; rr=Cyb[0][1]/(sv[0]*sv[1])
        bconst=bconst-w[b]*den.log()*0.5
        idx=[b,2+b]
        h=x0[idx[0]]/w[b]/sv[0]+IV(P['mu0'][:,2*b]); k=x0[idx[1]]/w[b]/sv[1]+IV(P['mu0'][:,2*b+1])
        P2=type(Q).Phi2(h,k,rr); Fh,Fk=type(Q).Phi2_grad(h,k,rr)
        m1=IV(P['mu0'][:,2*b]); m2=IV(P['mu0'][:,2*b+1])
        quad=(rr*(m1*m2)*(-2.0)+(m1.sqr()+m2.sqr()))/((1.0-rr.sqr())*2.0)
        blk=blk+w[b]*(quad+P2.log())
        grad[idx[0]]=grad[idx[0]]+Fh/P2/sv[0]; grad[idx[1]]=grad[idx[1]]+Fk/P2/sv[1]
    PG=[sum((Pinv[i][j]*grad[j] for j in range(1,4)),Pinv[i][0]*grad[0]) for i in range(4)]
    corr=sum((grad[i]*PG[i] for i in range(1,4)),grad[0]*PG[0])*0.5
    H=-(w[0]*w[0].log()+w[1]*w[1].log())
    val=H+macro+blk+bconst+corr-IV(P['c0'])+model.LOG2
    if os.environ.get('DBG')=='1':
        for nm,x in (('s2',s2),('Dn',Dn),('macro',macro),('blk',blk),('bconst',bconst),('corr',corr),('H',H),('G00',G[0][0]),('Gi00',Gi[0][0]),('Pm00',Pm[0][0]),('hv0',hv[0])): print('  ',nm,rng(x).lo,rng(x).hi-rng(x).lo)
    return val,okA&okP&okD
# ---------------- tilts ----------------
TILTS=[]
def make_tilt(q,e):
    r=joint.bound(q,e,c,p)
    use=r['up']<r['Psi'] and r['eps']<=1e-3*abs(r['up']-r['Psi'])
    if use:
        Pp,v,B,WW,n_,a,k,m=joint.plugin(q,e,c,p)
        rho=m/k; u=rho-1; phis=float(joint.f(u)); gp=float(joint.fp(u)); tau=r['tau']
        beta=gp/k; gl=-gp*rho/k; gam=gl+2*tau*k; c0=phis-beta*m-gl*k-tau*k*k
        epsF=cert.eps_cert(phis,gp,rho,k,tau)
        # eps_cert bounds sup_D(l_e - phi) for l_e = phis + gp (m - rho k)/k - tau (k_-k)^2 with the exact rationals of the floats;
        # UB uses l_u = c0 + beta m + gam k - tau k^2 (float coefficients).  sup_D(l_u - l_e) <= |dc0| + |dbeta| RMAX KMAX + |dgam| KMAX.
        Ff=cert.Fr; ph,gpF,rhF,kF,taF=map(Ff,(phis,gp,rho,k,tau))
        be_e=gpF/kF; ga_e=-gpF*rhF/kF+2*taF*kF; c0_e=ph-taF*kF*kF
        dl=abs(Ff(c0)-c0_e)+abs(Ff(beta)-be_e)*cert.RMAX*cert.KMAX+abs(Ff(gam)-ga_e)*cert.KMAX
        eps=float(np.nextafter(float(epsF+dl),np.inf))
        T=dict(a=np.array(a,float),beta=beta,gam=gam,tau=tau,c0=c0,eps=eps,v=r['v'],dual=1,q=q,e=e)
    else:
        T=dict(a=np.array([1.0,0.0]),beta=0.0,gam=0.0,tau=0.0,c0=0.0,eps=0.0,v=r['v'],dual=0,q=q,e=e)
    TILTS.append(T); return len(TILTS)-1
def trial(q,e,T,v0):
    if T['dual']:
        _,v,nrm,pr=joint.Psi_tilt(q,e,c,p,T['a'],T['beta'],T['gam'],T['tau'],v0.copy())
    else:
        pr=pair.PairProblem(q,e,c,p); v,_,_,nrm=pair.solve(pr,v0.copy())
    return pr.t_of(v[:4]),v[4:],v,nrm
S2CACHE={}
def evalboxes(B,tids,TR):
    n=len(B); qc=0.5*(B[:,0]+B[:,1]); ec=0.5*(B[:,2]+B[:,3])
    P=dict(a=np.array([TILTS[t]['a'] for t in tids]),beta=np.array([TILTS[t]['beta'] for t in tids]),gam=np.array([TILTS[t]['gam'] for t in tids]),
           tau=np.array([TILTS[t]['tau'] for t in tids]),c0=np.array([TILTS[t]['c0'] for t in tids]),t0=TR[:,:4],mu0=TR[:,4:8])
    eps=np.array([TILTS[t]['eps'] for t in tids]); t1=TR[:,8]
    hq=0.5*(B[:,1]-B[:,0]); he=0.5*(B[:,3]-B[:,2])
    hq=iv.up(np.maximum(hq,np.maximum(qc-B[:,0],B[:,1]-qc))); he=iv.up(np.maximum(he,np.maximum(ec-B[:,2],B[:,3]-ec)))
    Q=TM2.var(0,qc,None,hq,he); E=TM2.var(1,ec,None,hq,he)
    U,ok=UB(Q,E,P)
    M=2.0*model.sigma_lower(E,t1)-U-IV(eps)
    lb=M.range()
    aq=(M.c[1].abs()).hi*hq+(M.c[3].abs()).hi*hq**2+0.5*(M.c[4].abs()).hi*hq*he
    ae=(M.c[2].abs()).hi*he+(M.c[5].abs()).hi*he**2+0.5*(M.c[4].abs()).hi*hq*he
    Mc=M
    lbv=np.where(ok&np.isfinite(lb.lo),lb.lo,-np.inf)
    return lbv,aq,ae,M.c[0].lo,(M.R.hi-M.R.lo)
if __name__=="__main__":
    # usage: python ct3.py EDGES(comma list) Q_HI RATIO QFLOOR QA_FILE
    es=[float(x) for x in sys.argv[1].split(',')]; Q_HI=float(sys.argv[2]); RAT=float(sys.argv[3]); QFLOOR=float(sys.argv[4])
    MAXIT=int(os.environ.get('MAXIT','40'))
    qa=np.load(sys.argv[5]); te=model.tau_quantities(IV(qa[0],qa[1]))['e']   # tau-boxes of cn3 and their e-ranges
    NS=len(es)-1
    log(f"# ct3 c=0.9 p=3: e edges {es}, q up to {Q_HI}, cells ratio {RAT}, q floor {QFLOOR}, near-origin prefixes from {sys.argv[5]}")
    sys.path.insert(0,HERE); from cf3_helpers import tau_of_e
    worst=np.inf; nbox=0; fails=[]
    for s in range(NS):
        el,eh=es[s],es[s+1]; ts=time.time()
        hit=(te.hi>=el)&(te.lo<=eh)
        assert hit.any() and te.lo[hit].min()<=el and te.hi[hit].max()>=eh, "cn3 tau-boxes do not cover the strip"
        Q_LO=max(QFLOOR,float(qa[3][hit].min()))
        qe=[Q_LO]
        while qe[-1]<Q_HI: qe.append(min(Q_HI,qe[-1]*RAT))
        todo=[]
        for i in range(len(qe)-1):
            tid=make_tilt(0.5*(qe[i]+qe[i+1]),0.5*(el+eh)); todo.append((qe[i],qe[i+1],el,eh,tid,0))
        nb=0; it=0; nt0=len(TILTS)
        while todo:
            it+=1; B=np.array([t[:4] for t in todo]); tids=[t[4] for t in todo]; TR=np.zeros((len(todo),9))
            for i,(ql,qh,a,b,tid,fr) in enumerate(todo):
                qc=0.5*(ql+qh); ec=0.5*(a+b); T=TILTS[tid]
                t0,mu0,v,nrm=trial(qc,ec,T,T['v']); TR[i,:4]=t0; TR[i,4:8]=mu0; TR[i,8]=tau_of_e(ec)
            with np.errstate(all='ignore'):
                lb,AQ,AE,MC,_=evalboxes(B,tids,TR)
            nxt=[]
            for i,(ql,qh,a,b,tid,fr) in enumerate(todo):
                if lb[i]>0: nb+=1; worst=min(worst,lb[i]); continue
                if it>=MAXIT or (qh-ql<1e-9 and b-a<1e-10):
                    fails.append((ql,qh,a,b,lb[i])); continue
                # retilt children once the inherited tilt has failed twice
                ntid=tid
                if MC[i]<=0 and fr>=1: ntid=make_tilt(0.5*(ql+qh),0.5*(a+b)); fr=0   # centre itself fails: tilt mismatch
                if not (AE[i]>AQ[i]): m=0.5*(ql+qh); nxt+=[(ql,m,a,b,ntid,fr+1),(m,qh,a,b,ntid,fr+1)]
                else: m=0.5*(a+b); nxt+=[(ql,qh,a,m,ntid,fr+1),(ql,qh,m,b,ntid,fr+1)]
            todo=nxt
            if os.environ.get('VERB')=='1': log(f"   it {it}: {len(todo)} left, certified {nb}, tilts {len(TILTS)}")
        nbox+=nb
        log(f"strip {s} e=[{el:.8f},{eh:.8f}] q=[{Q_LO:.5f},{Q_HI}] boxes={nb} tilts={len(TILTS)-nt0} fails_total={len(fails)} min_lb={worst:.3e} max_eps={max(T['eps'] for T in TILTS):.2e} ({time.time()-ts:.0f}s, total {time.time()-t00:.0f}s)")
    for f_ in fails[:50]: log(f"FAIL q=[{f_[0]!r},{f_[1]!r}] e=[{f_[2]!r},{f_[3]!r}] lb={f_[4]:.3e}")
    log(f"# DONE {NS} strips, {nbox} boxes certified, {len(fails)} failed boxes, {len(TILTS)} tilts, smallest certified lower bound {worst:.3e}, {time.time()-t00:.0f}s")
