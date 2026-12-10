# Lemma K' interval certificate, (c,p)=(0.9,3), b=0: corner K and the 787 gap boxes, q in (0,Q], e in [E_A, E_t).
#
#   Psi_Omega(q;e) <= Psi^{l_q}(q;e) + eps(l_q),  eps(l_q)=0 (C-NEAR-1-v3 4.2 with u*=A0 q, k*=k0(e)=2-ybar(e)),
#   Psi^{l_q} <= UB(q) := ct3.UB (strong-concavity upper bound, cert.py Psi_up) at the trial point (t0(q),mu0(q)),
#   t0(q),mu0(q) = certify-even path zeta0+q zeta1+q^2 zeta2, mu0+q mu1+q^2 mu2 mapped to block sums by model.pair_upper.
#   UB(q) - 2Sigma(e) = a2 q^2 + a3 q^3 + ... + a_n q^n + R q^{n+1}  (univariate Taylor model tm.TM on [0,Q], per tau-box).
#   a0 = 2Sigma and a1 = 0 analytically; a2 <= A2 := min(computed a2, 1/2 D_hi B_lo) (D_hi = D(tau_hi) <= 0; code KT:204), B = kappa - A0^2/(2-ybar)  (NOTES.md 8.2, RIGOR.md 5).
#   Pass on a tau-box:  A2 <= 0  and  a3 + a4 X + ... + R X^{n-2} < 0 on X=[0,Q]  (then UB-2Sigma < 0 for 0<q<=Q).
# Reuses the read-only package code (certify-even model/tm/iv, odd-p-trunc ct3 helpers); the UB body is ct3.UB
# with jets replaced by Taylor models (marked "TM:" below).  Nothing in the package is modified.
# usage: python3 kTM.py E_A TW Q NORD   (tau-box width TW, from tau(E_A) to the upper bracket of tau_t)
import os,sys,time
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
PKG=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
    '../../manuscript/ising-2p-v0.1/evidence/odd-p-trunc/calc/cont'))
sys.path.insert(0,PKG)
import m3, numpy as np, iv, pair, joint
from m3 import model
from iv import IV
from tm import TM
from cf3_helpers import tau_of_e
import ct3
if os.environ.get('TM_IVTAIL')=='1': import tm_ivtail   # interval Phi2 tail (RIGOR.md 10); replaces TM.Phi2 in this process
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

# ---- tau_t bracket (as cn3) ----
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
assert Dpt(TT_LO).hi[0]<0 and Dpt(TT_HI).lo[0]>0 and TT_LO<TT_HI, "tau_t bracket ends not certified"
log(f"# tau_t in [{TT_LO!r},{TT_HI!r}]; D(lo).hi={Dpt(TT_LO).hi[0]:+.3e}<0, D(hi).lo={Dpt(TT_HI).lo[0]:+.3e}>0; E_t in [{model.tau_quantities(IV(np.array([TT_LO])))['e'].lo[0]!r},{model.tau_quantities(IV(np.array([TT_HI])))['e'].hi[0]!r}]")
TA=float(np.floor(tau_of_e(E_A)*1e7-20)/1e7)
eA=model.tau_quantities(IV(np.array([TA])))['e']
log(f"# tau start {TA!r}: e(tau start) in [{eA.lo[0]!r},{eA.hi[0]!r}]; this run covers e >= {eA.lo[0]!r}  (must be <= E_A={E_A!r})")
assert eA.hi[0]<=E_A
# D increasing on [TA,TT_HI]: jet evaluation of the formula of model.tau_quantities (model.py:98-106).
# model.tau_quantities itself is not jet-compatible (model.py:96 replaces u by an endpoint enclosure), so its formula is
# written once as tq_formula(m,u) in the same operation order, and checked BITWISE against model.tau_quantities on IV points.
from jet import Jet
def tq_formula(m,u):
    S0,P_,B0,A_=model.S0,model.P,model.B0,model.A
    R=B0+S0*u
    y2=(R-(float(P_*(P_-2))*(1.0-C)*m)/(2.0*S0))/(2.0+float(P_)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C)
    Vy=1.0-(C/A_)*(m*u)
    return dict(ybar=ybar,Vy=Vy,D=ybar+Vy-2.0)
for tt_ in np.linspace(TA,TT_HI,7):
    Tp=IV(np.array([tt_])); ref=model.tau_quantities(Tp); mine=tq_formula(ref['m'],ref['u'])
    for k_ in ('ybar','Vy','D'):
        assert mine[k_].lo[0]==ref[k_].lo[0] and mine[k_].hi[0]==ref[k_].hi[0], f"tq_formula differs from model.tau_quantities ({k_})"
def D_jet(T):
    t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m
    return tq_formula(m,u)['D']
ed0=np.append(np.arange(TA,TT_HI,1e-5),TT_HI); Dj=D_jet(IV(ed0[:-1],ed0[1:]))
log(f"# D'(tau) >= {Dj.c[1].lo.min():.4e} on [{TA},{TT_HI}] (jet of tq_formula, which equals model.tau_quantities bitwise at 7 points)"); assert Dj.c[1].lo.min()>0

# ---- second-order path coefficients (any value is valid; fitted as cn3.zm2) ----
def zm2(t):
    d=model.tau_quantities(IV(np.array([t]))); e=float(d['e'].mid()[0])
    h=0.01; P0,v0,_=pair.Psi(0.0,e,c,p); out=[]
    for q in (h,-h):
        P,v,_=pair.Psi(q,e,c,p,v0=v0); pr=pair.PairProblem(q,e,c,p); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
    pr=pair.PairProblem(0,e,c,p); z0=np.linalg.solve(pr.Lc.T,v0[:4])
    return np.concatenate([(out[0][0]+out[1][0]-2*z0)/(2*h*h),(out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)])
tg=np.linspace(TA,TT_HI,5); Z2=np.array([zm2(t) for t in tg])

# ---- boxes ----
SAB_PE=float(os.environ.get('SAB_PE','0'))     # SABOTAGE TEST ONLY: shift E inside UB (must make the run fail)
SAB_A2S=float(os.environ.get('SAB_A2S','1'))   # SABOTAGE TEST ONLY: sign of the analytic a2 (must make the run fail)
if SAB_PE!=0 or SAB_A2S!=1: log(f"# !!! SABOTAGE TEST: SAB_PE={SAB_PE} SAB_A2S={SAB_A2S} (not a certificate)")
def certify(T,last,tag):
    nb=T.lo.shape[0]; tc=T.mid()
    d,z0,z1,m0,m1,D1=model.path_coeffs(T)
    Zf=[np.interp(tc,tg,Z2[:,i]) for i in range(8)]
    q=TM.var(NORD,QQ,(nb,))
    zeta=[q*z1[i]+z0[i]+q.sqr()*IV(Zf[i]) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(Zf[4+i]) for i in range(4)]
    U0,parts=model.pair_upper(q,d['e'],zeta,mu,want_parts=True)       # t(q) of the CE path
    t0=parts['t']
    k0=2.0-d['ybar']                                                  # k* at q=0 (NOTES.md 8.1, H5)
    x=q*A0
    fp=x.sqr()*0.5*(x+1.0).recip()                                    # F'(r*) = u^2/(2(1+u)), exact
    flow=x*x.sqr()*(1.0/6.0)-x.sqr().sqr()*0.125                      # <= f(u) for 0<=u<=1 (alternating series)
    tau=x.sqr()*k0.sqr().recip()                                      # tau k0^2 = u^2
    beta=fp*k0.recip(); gam=-(fp*(x+1.0)*k0.recip())+tau*k0*2.0; c0=flow-x.sqr()
    U,ok=UB(q,d['e']+SAB_PE,t0,mu,beta,gam,tau,c0)
    # analytic q^0..q^2 coefficients: a0=2Sigma, a1=0, a2=1/2 D B with B = kappa - A0^2/(2-ybar)  (NOTES.md 8.2)
    Bv=d['kappa']-k0.recip()*(A0*A0); Blo=Bv.lo
    an2=(Bv*d['D']*0.5)*SAB_A2S
    S2=d['Sig']*2.0
    c_a0=bool(np.all((U.a[0].lo<=S2.hi)&(U.a[0].hi>=S2.lo)))
    c_a1=bool(np.all((U.a[1].lo<=0.0)&(U.a[1].hi>=0.0)))
    c_a2=bool(np.all((U.a[2].lo<=an2.hi)&(U.a[2].hi>=an2.lo)))
    log(f"# [{tag}] consistency: a0 meets 2Sigma {c_a0} (max |a0-2Sig| gap {np.max(np.maximum(U.a[0].lo-S2.hi,S2.lo-U.a[0].hi)):+.2e}); a1 contains 0 {c_a1}; computed a2 meets analytic a2 {c_a2}")
    assert c_a0 and c_a1 and c_a2, f"[{tag}] consistency check failed"
    qh=model.tau_quantities(IV(T.hi)); Dhi=qh['D'].hi
    a2a=SAB_A2S*np.where(Blo>0,np.where(last,0.0,np.where(Dhi<=0,iv.up(0.5*Dhi*Blo),np.inf)),np.inf)
    A2=np.minimum(U.a[2].hi,a2a)
    XS=np.linspace(0,QQ,NC+1)
    good=ok&(A2<=0); rmax=np.full(nb,-np.inf)
    for i in range(1,NC+1):
        Xi=IV(XS[i-1],XS[i])
        r=U.R
        for k in range(NORD,2,-1): r=r*Xi+U.a[k]
        good&=(r.hi<0); rmax=np.maximum(rmax,r.hi)
    log(f"# [{tag}] B_lo min {Blo.min():.5f}; computed a2.hi range [{U.a[2].hi.min():+.3e},{U.a[2].hi.max():+.3e}], analytic a2a max {a2a.max():+.3e}")
    log(f"# [{tag}] a3 range [{U.a[3].lo.min():+.5f},{U.a[3].hi.max():+.5f}]  a4 range [{U.a[4].lo.min():+.4f},{U.a[4].hi.max():+.4f}]  |R|max {np.max(np.maximum(abs(U.R.lo),abs(U.R.hi))):.3e}")
    return d,U,ok,good,rmax,A2,Dhi
# point-tau consistency cells (width ~1e-13), strictly below the tau_t bracket
pts=np.linspace(TA,TT_LO-1e-9,int(os.environ.get('NPT','6')))
Tp=IV(pts,pts+1e-13)
dP,UP,okP_,goodP,rmaxP,A2P,DhiP=certify(Tp,np.zeros(len(pts),bool),'point-tau')
log(f"# [point-tau] {len(pts)} cells, pass {goodP.sum()}, worst {rmaxP.max():+.5f}")
assert goodP.all(), "point-tau cells do not pass"
# zero-width tau cells (T=[t,t], as review/math/tmpt.py:7)
Tz=IV(pts,pts.copy())
dZ,UZ,okZ_,goodZ,rmaxZ,A2Z,DhiZ=certify(Tz,np.zeros(len(pts),bool),'zero-width-tau')
log(f"# [zero-width-tau] {len(pts)} cells, pass {goodZ.sum()}, worst {rmaxZ.max():+.5f}")
assert goodZ.all(), "zero-width tau cells do not pass"
# main cover
ed=[TA+i*TW for i in range(int((TT_HI-TA)/TW)+1)]; ed=[x for x in ed if x<TT_HI]+[TT_HI]
assert ed[-1]==TT_HI and ed[0]==TA and all(ed[i]<ed[i+1] for i in range(len(ed)-1)), "cover must end exactly at TT_HI"
T=IV(np.array(ed[:-1]),np.array(ed[1:])); nb=len(ed)-1
last=np.array(ed[1:])>TT_LO          # cells reaching the tau_t bracket: a2<=0 used only for e<E_t (d>0)
d,U,ok,good,rmax,A2,Dhi=certify(T,last,'cover')
for i in range(nb):
    if i%max(1,nb//12)==0 or i==nb-1 or not good[i]:
        log(f"tau=[{ed[i]:.8f},{ed[i+1]:.8f}] e=[{d['e'].lo[i]:.10f},{d['e'].hi[i]:.10f}] D_hi={Dhi[i]:+.3e} A2={A2[i]:+.3e} max_cells(a3+..)={rmax[i]:+.5f} ok={ok[i]} PASS={good[i]}")
log(f"# RESULT boxes {nb}, pass {good.sum()}, fail {nb-good.sum()}; tau in [{TA!r},{TT_HI!r}] (e from {eA.lo[0]!r} to E_t); q in (0,{QQ}]; worst max(a3+a4X+..+RX^(n-2)) = {rmax.max():+.5f} ({time.time()-t00:.0f}s)")
# float cross-check at the centre of box 0: TM value at q=QQ/2 vs joint.Psi_tilt (a=(1,0)) - c0
i0=0; qq=QQ/2; e0=float(d['e'].mid()[i0]); k0f=2.0-float(d['ybar'].mid()[i0]); u=A0*qq
fpf=u*u/(2*(1+u)); tauf=u*u/k0f**2; bf=fpf/k0f; gf=-fpf*(1+u)/k0f+2*tauf*k0f; c0f=u**3/6-u**4/8-u*u
P0,v0,_=pair.Psi(qq,e0,c,p); pr=pair.PairProblem(qq,e0,c,p)
Pl,vl,nrm,_=joint.Psi_tilt(qq,e0,c,p,np.array([1.0,0.0]),bf,gf,tauf,v0.copy())
val=sum(U.a[k].mid()[i0]*qq**k for k in range(NORD+1))
log(f"# float check box0 q={qq}: TM poly {val:.12f}  float Psi^l {Pl-c0f:.12f}  (Psi {P0:.12f}, res {nrm:.0e})")
log("# DONE")
