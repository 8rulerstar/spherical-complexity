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

# ---- tau_t bracket (as cn3) ----
def Dpt(t): return model.tau_quantities(IV(np.array([t])))['D']
lo,hi=1.0,1.4
for _ in range(200):
    mid=0.5*(lo+hi)
    if mid in (lo,hi): break
    d=Dpt(mid)
    if d.hi[0]<0: lo=mid
    elif d.lo[0]>0: hi=mid
    else: break
TT_LO,TT_HI=lo,hi
log(f"# tau_t in [{TT_LO!r},{TT_HI!r}]; E_t in [{model.tau_quantities(IV(np.array([TT_LO])))['e'].lo[0]!r},{model.tau_quantities(IV(np.array([TT_HI])))['e'].hi[0]!r}]")
TA=float(np.floor(tau_of_e(E_A)*1e7-20)/1e7)
eA=model.tau_quantities(IV(np.array([TA])))['e']
log(f"# tau start {TA!r}: e(tau start) <= {eA.hi[0]!r}  (must be <= E_A={E_A!r})")
assert eA.hi[0]<=E_A
# D increasing on [TA,TT_HI] (jet as cn3.D_jet)
from jet import Jet
def D_jet(T):
    t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m
    S0,P_=model.S0,model.P
    y2=(S0*u-(m*(float(P_*(P_-2))*(1.0-C)))/(2.0*S0))/(2.0+float(P_)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C); Vy=1.0-(C/model.A)*(m*u)
    return ybar+Vy-2.0
ed0=np.append(np.arange(TA,TT_HI,1e-5),TT_HI); Dj=D_jet(IV(ed0[:-1],ed0[1:]))
log(f"# D'(tau) >= {Dj.c[1].lo.min():.4e} on [{TA},{TT_HI}]"); assert Dj.c[1].lo.min()>0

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
ext=float(os.environ.get('EXT','0')); TEND=TT_HI+ext
ed=[TA+i*TW for i in range(int((TEND-TA)/TW)+1)]; ed=[x for x in ed if x<TEND]+[TEND]
if os.environ.get('PT'):
    pts=np.linspace(TA,TT_LO,int(os.environ['PT'])); ed=None
if os.environ.get('PT'):
    T=IV(pts,pts+1e-13); ed=list(pts)+[pts[-1]+1e-13]
else: T=None

if T is None: T=IV(np.array(ed[:-1]),np.array(ed[1:]))
nb=T.lo.shape[0]; tc=T.mid()
d,z0,z1,m0,m1,D1=model.path_coeffs(T)
Zf=[np.interp(tc,tg,Z2[:,i]) for i in range(8)]
q=TM.var(NORD,QQ,(nb,))
zeta=[q*z1[i]+z0[i]+q.sqr()*IV(Zf[i]) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(Zf[4+i]) for i in range(4)]
U0,parts=model.pair_upper(q,d['e'],zeta,mu,want_parts=True)       # untilted CE bound (sanity) and t(q)
t0=parts['t']
k0=2.0-d['ybar']                                                  # k* at q=0 (NOTES.md 8.1, H5)
x=q*A0
fp=x.sqr()*0.5*(x+1.0).recip()                                    # F'(r*) = u^2/(2(1+u)), exact
flow=x*x.sqr()*(1.0/6.0)-x.sqr().sqr()*0.125                      # <= f(u) for 0<=u<=1 (alternating series)
tau=x.sqr()*k0.sqr().recip()                                      # tau k0^2 = u^2
beta=fp*k0.recip(); gam=-(fp*(x+1.0)*k0.recip())+tau*k0*2.0; c0=flow-x.sqr()
U,ok=UB(q,d['e']+float(os.environ.get('PE','0')),t0,mu,beta,gam,tau,c0)
log(f"# TM built ({time.time()-t00:.0f}s); flags ok on {ok.sum()}/{nb} boxes")
# sanity: a0 encloses 2Sigma, a1 encloses 0
S2lo=2.0*model.sigma_lower(d['e'],np.array([tau_of_e(float(e)) for e in d['e'].mid()]))
log(f"# a0 width max {np.max(U.a[0].hi-U.a[0].lo):.2e}; a0.hi-2Sigma_low max {np.max(U.a[0].hi-S2lo.lo):.2e}; a1 encl [{U.a[1].lo.min():+.2e},{U.a[1].hi.max():+.2e}]")
# analytic q^2 coefficient: a2 = -1/2 d B, B = kappa - A0^2/(2-ybar)
qh=model.tau_quantities(IV(T.hi)); Dhi=qh['D'].hi
Bv=d['kappa']-k0.recip()*(A0*A0)
Blo=Bv.lo
last=T.hi>TT_LO
a2a=float(os.environ.get('A2S','1'))*np.where(Blo>0,np.where(last,0.0,np.where(Dhi<=0,iv.up(0.5*Dhi*Blo),np.inf)),np.inf)
A2=np.minimum(U.a[2].hi,a2a)
X=IV(0.0,QQ); XS=np.linspace(0,QQ,NC+1)
good=ok&(A2<=0); vmax=np.full(nb,-np.inf); rmax=np.full(nb,-np.inf)
for i in range(1,NC+1):
    Xi=IV(XS[i-1],XS[i])
    r=U.R
    for k in range(NORD,2,-1): r=r*Xi+U.a[k]
    good&=(r.hi<0); rmax=np.maximum(rmax,r.hi); vmax=np.maximum(vmax,iv.up(A2+(r*Xi).hi))
aa=iv.up(0.5*(-qh['D'].hi*0+model.tau_quantities(IV(T.lo))['D'].lo)*Bv.hi)   # lower end of -1/2 d B on the box (sanity only)
log(f"# sanity: analytic a2 in [{aa.min():+.3e},..] vs computed a2 encl lo min {U.a[2].lo.min():+.3e}; boxes where computed lo > analytic upper: {int(np.sum(U.a[2].lo>a2a))}")
log(f"# B_lo min {Blo.min():.5f}; computed a2.hi range [{U.a[2].hi.min():+.3e},{U.a[2].hi.max():+.3e}], analytic a2a max {a2a.max():+.3e}")
log(f"# a3 range [{U.a[3].lo.min():+.5f},{U.a[3].hi.max():+.5f}]  a4 range [{U.a[4].lo.min():+.4f},{U.a[4].hi.max():+.4f}]  |R|max {np.max(np.maximum(abs(U.R.lo),abs(U.R.hi))):.3e}")
for i in range(nb):
    if i%max(1,nb//12)==0 or i==nb-1 or not good[i]:
        log(f"tau=[{ed[i]:.8f},{ed[i+1]:.8f}] e=[{d['e'].lo[i]:.10f},{d['e'].hi[i]:.10f}] D_hi={Dhi[i]:+.3e} A2={A2[i]:+.3e} max_cells(a3+..)={rmax[i]:+.5f} ok={ok[i]} PASS={good[i]}")
log(f"# RESULT boxes {nb}, pass {good.sum()}, fail {nb-good.sum()}; tau in [{TA!r},{TT_HI!r}] (e from <= {eA.hi[0]!r} to E_t); q in (0,{QQ}]; worst max(a3+a4X+..+RX^(n-2)) = {rmax.max():+.5f} ({time.time()-t00:.0f}s)")
# CONSISTENCY (reviewer)
Sg=d['Sig']; a0=U.a[0]
an=Bv*d['D']*0.5
log(f"#RV a0 encl 2Sig: {np.all((a0.lo<=2*Sg.hi)&(a0.hi>=2*Sg.lo))} min(a0.hi-2Sig.lo) {np.min(a0.hi-2*Sg.lo):.2e} min(2Sig.hi-a0.lo) {np.min(2*Sg.hi-a0.lo):.2e}; a1 has 0: {np.all((U.a[1].lo<=0)&(U.a[1].hi>=0))}; a2 meets analytic: {np.all((U.a[2].lo<=an.hi)&(U.a[2].hi>=an.lo))}")
log(f"#RV a2 comp [{U.a[2].lo[:3]},{U.a[2].hi[:3]}] analytic [{an.lo[:3]},{an.hi[:3]}] a1 [{U.a[1].lo[:2]},{U.a[1].hi[:2]}]")
log(f"#RV pass {good.sum()}/{nb}; A2>0 boxes {int(np.sum(~(A2<=0)))}; cubic fail {int(np.sum(~(rmax<0)))}; ok fail {int(np.sum(~ok))}")
# float cross-check at the centre of box 0: TM value at q=QQ/2 vs joint.Psi_tilt (a=(1,0)) - c0
i0=0; qq=QQ/2; e0=float(d['e'].mid()[i0]); k0f=2.0-float(d['ybar'].mid()[i0]); u=A0*qq
fpf=u*u/(2*(1+u)); tauf=u*u/k0f**2; bf=fpf/k0f; gf=-fpf*(1+u)/k0f+2*tauf*k0f; c0f=u**3/6-u**4/8-u*u
P0,v0,_=pair.Psi(qq,e0,c,p); pr=pair.PairProblem(qq,e0,c,p)
Pl,vl,nrm,_=joint.Psi_tilt(qq,e0,c,p,np.array([1.0,0.0]),bf,gf,tauf,v0.copy())
val=sum(U.a[k].mid()[i0]*qq**k for k in range(NORD+1))
log(f"# float check box0 q={qq}: TM poly {val:.12f}  float Psi^l {Pl-c0f:.12f}  (Psi {P0:.12f}, res {nrm:.0e})")
log("# DONE")
