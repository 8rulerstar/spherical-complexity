# Interval certificate, small overlaps:  for every tau in [TAU_LO, tau_t] (e=e(tau) in [e(TAU_LO), E_t]) and 0<q<=QN,
#   Psi(q;e) <= U(q;tau) < 2 Sigma(e).
# U = explicit upper bound along a symmetric path (PROOF.md sec.3-4), expanded as a Taylor model in q on [0,QN]:
#   U(q) in 2Sigma + a2 q^2 + a4 q^4 + a6 q^6 + a8 q^8 + q^9 R      (odd coefficients vanish: U is even; U(0)=2Sigma exactly)
# a2: either the computed enclosure ("comp") or the analytic value kappa*D/2 ("anal", needs the exact first-order path).
# usage: python cert_near.py TAU_LO tau_width QN  > ../logs/cert_near.log
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, iv, model
from iv import IV
from tm import TM
from jet import Jet
NORD=8
ANAL_FROM=float(os.environ.get('ANAL_FROM','-99')); MINW=float(os.environ.get('MINW','1e-6')); TAU_LO=float(sys.argv[1]); TW=float(sys.argv[2]); QN=float(sys.argv[3])
t00=time.time()
def log(*a): print(*a,flush=True)
log(f"# ANAL_FROM={ANAL_FROM} (analytic a2 allowed only for tau>=ANAL_FROM)")
log(f"# cert_near: c=0.9 p=4 b=0, TM order {NORD}, Q={QN}, tau from {TAU_LO}, initial tau width {TW}")
# ---- 1. tau_t: D(tau)=0 bracket by point enclosures ----
def Dpt(t): return model.tau_quantities(IV(np.array([t])))['D']
lo,hi=1.0,1.5
assert Dpt(lo).hi[0]<0 and Dpt(hi).lo[0]>0
for _ in range(200):
    mid=0.5*(lo+hi)
    if mid in (lo,hi): break
    d=Dpt(mid)
    if d.hi[0]<0: lo=mid
    elif d.lo[0]>0: hi=mid
    else: break
TT_LO,TT_HI=lo,hi
qt_lo=model.tau_quantities(IV(np.array([TT_LO]))); qt_hi=model.tau_quantities(IV(np.array([TT_HI])))
log(f"# tau_t in [{TT_LO!r},{TT_HI!r}]  D(lo)<={qt_lo['D'].hi[0]:.3e}  D(hi)>={qt_hi['D'].lo[0]:.3e}")
log(f"# E_t in [{qt_lo['e'].lo[0]!r},{qt_hi['e'].hi[0]!r}]   Sigma(E_t)>={min(qt_lo['Sig'].lo[0],qt_hi['Sig'].lo[0]):.6f}")
ql=model.tau_quantities(IV(np.array([TAU_LO])))
log(f"# e(TAU_LO) in [{ql['e'].lo[0]!r},{ql['e'].hi[0]!r}]  Sigma>={ql['Sig'].lo[0]:.6e}")
# ---- 2. monotonicity of D in tau (D'>0) and ybar>-1 on [TAU_LO, TT_HI] ----
def D_jet(T):
    t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m
    C,A,S0,P=model.C,model.A,model.S0,model.P
    y2=(S0*u-(m*(float(P*(P-2))*(1.0-C)))/(2.0*S0))/(2.0+float(P)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C); Vy=1.0-(C/A)*(m*u)
    return ybar+Vy-2.0, ybar
edges=np.arange(TAU_LO,TT_HI,1e-3); edges=np.append(edges,TT_HI)
T=IV(edges[:-1],edges[1:]); Dj,yb=D_jet(T)
log(f"# D'(tau) min over [{TAU_LO},{TT_HI}] (jets, {len(edges)-1} boxes): {Dj.c[1].lo.min():.4e}   min ybar: {yb.c[0].lo.min():.4f}")
assert Dj.c[1].lo.min()>0 and yb.c[0].lo.min()>-1
# ---- 3. second-order path coefficients (any choice is valid; numerical fit) ----
import pair
def zm2(t):
    d=model.tau_quantities(IV(np.array([t]))); e=float(d['e'].mid()[0])
    h=0.02; P0,v0,_=pair.Psi(0.0,e,0.9,4); out=[]
    for q in (h,-h):
        P,v,_=pair.Psi(q,e,0.9,4,v0=v0); pr=pair.PairProblem(q,e,0.9,4); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
    pr=pair.PairProblem(0,e,0.9,4); z0=np.linalg.solve(pr.Lc.T,v0[:4])
    return float(((out[0][0]+out[1][0]-2*z0)/(2*h*h)).mean()), float(((out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)).mean())
tg=np.linspace(TAU_LO,TT_HI,41); Z2=np.array([zm2(t) for t in tg])
log(f"# path z2,m2 fitted at 41 tau points ({time.time()-t00:.0f}s)")
# ---- 4. certify boxes ----
XS=np.linspace(0,QN,401)[1:]
def check(T,tb_is_last):
    n=len(T.lo); tc=T.mid()
    d,z0,z1,m0,m1,D1=model.path_coeffs(T)
    z2=np.interp(tc,tg,Z2[:,0]); m2=np.interp(tc,tg,Z2[:,1])
    q=TM.var(NORD,QN,(n,))
    zeta=[q*z1[i]+z0[i]+q.sqr()*IV(z2) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(m2) for i in range(4)]
    U=model.pair_upper(q,d['e'],zeta,mu)
    a2c=U.a[2].hi
    # analytic: kappa*D/2 <= kappa_lo*D(tau_hi)/2 (D increasing, D(tau_hi)<=0); last box: D<=0 only
    Db=model.tau_quantities(IV(T.hi))['D'].hi
    a2a=np.where(tb_is_last,0.0,np.where(Db<=0,d['kappa'].lo*Db*0.5,np.inf))
    a2a=np.where(a2a==0.0,0.0,iv.up(a2a))
    res={}
    for name,A2 in (("comp",a2c),("anal",np.minimum(a2c,a2a))):
        worst=np.full(n,-np.inf)
        for i in range(len(XS)):
            xl=XS[i-1] if i>0 else 0.0; xh=XS[i]; X=IV(xl,xh)
            # A2/x^2 <= A2/xh^2 when A2<=0; if A2>0 the box fails anyway
            v=np.where(A2<=0,A2/xh**2,np.inf)
            s=U.a[4]+U.a[6]*X.sqr()+U.a[8]*(X**4)+U.R*(X**5)
            worst=np.maximum(worst,iv.up(v+s.hi))
        res[name]=worst
    return res,d,U
ed=[TAU_LO+i*TW for i in range(int((TT_HI-TAU_LO)/TW)+1)]
ed=[x for x in ed if x<TT_HI]+[TT_HI]
todo=[(ed[i],ed[i+1]) for i in range(len(ed)-1)]
done=[]; nanal=0; minw=TW
while todo:
    T=IV(np.array([a for a,b in todo]),np.array([b for a,b in todo]))
    last=np.array([b>=TT_HI for a,b in todo])
    res,d,U=check(T,last)
    nxt=[]
    for i,(a,b) in enumerate(todo):
        if res['comp'][i]<0: done.append((a,b,'comp',res['comp'][i],float(d['e'].lo[i]),float(d['e'].hi[i])))
        elif res['anal'][i]<0 and a>=ANAL_FROM: done.append((a,b,'anal',res['anal'][i],float(d['e'].lo[i]),float(d['e'].hi[i]))); nanal+=1
        else:
            if b-a<MINW: log(f"FAIL tau=[{a!r},{b!r}] comp={res['comp'][i]:.3e} anal={res['anal'][i]:.3e}"); raise SystemExit
            m=0.5*(a+b); nxt+=[(a,m),(m,b)]; minw=min(minw,(b-a)/2)
    log(f"# pass: {len(todo)} boxes, {len(todo)-len(nxt)//2} certified, {len(nxt)//2} split ({time.time()-t00:.0f}s)")
    todo=nxt
done.sort()
assert done[0][0]==TAU_LO and done[-1][1]==TT_HI and all(done[i][1]==done[i+1][0] for i in range(len(done)-1))
log(f"# RESULT: {len(done)} tau-boxes cover [{TAU_LO!r},{TT_HI!r}] contiguously; {nanal} use the analytic a2; min width {minw:.2e}")
an=[x for x in done if x[2]=='anal']
if an: log(f"# analytic a2 used on tau in [{an[0][0]!r},{an[-1][1]!r}]  (e in [{an[0][4]:.9f},{an[-1][5]:.9f}])")
log(f"# worst margin (units of q^4): {max(x[3] for x in done):.4e}")
log(f"# e range: e(TAU_LO)<={done[0][4]!r} ... E_t (tau_t<=TT_HI)")
for a,b,kind,wv,el,eh in done[::max(1,len(done)//40)]+[done[-1]]:
    log(f"{a:.8f} {b:.8f} {kind} worst/q^4={wv:+.4e} e=[{el:.6f},{eh:.6f}]")
log(f"# total {time.time()-t00:.0f}s")
