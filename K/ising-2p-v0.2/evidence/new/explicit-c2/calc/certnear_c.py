# Interval certificate, small overlaps, with c as a variable (p=4, b=0).
# For every c-box [c_lo,c_hi] of a dyadic grid on [C_LO,C_HI] (C_HI may be 1: boxes are closed and c=1 enters only as a limit
# of the enclosure), and every (c,tau) with tau in [tau_L,tau_H] and D(tau;c)<=0, and every 0<q<=QN:
#     Psi_c(q;e(tau;c)) <= U(q;tau,c) < 2 Sigma_c(e(tau;c)).
# tau_L: e(tau_L;c) <= E1 for all c in the box.  tau_H: D(tau_H;c) > 0 for all c in the box.  D increasing in tau (checked).
# U: path upper bound of ../../certify-even/PROOF.md sec.4-5, Taylor model in q of order 8 (U even, U(0)=2Sigma exactly).
# a2: computed enclosure ("comp"), or kappa*D/2 <= kappa_lo*D(tau_hi)/2 when D<=0 on the whole box ("anal"),
#     or a2<=0 on the D<=0 part of a box where D changes sign ("cut": the conclusion is claimed only for D<=0 points).
# usage: python certnear_c.py C_LO C_HI NC QN E1 > ../logs/near_<tag>.log      (C_LO,C_HI,QN,E1 exact dyadic rationals "a/b")
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, iv, modelc as M
from fractions import Fraction as F
from iv import IV
from tm import TM
from jet import Jet
import pair, taurange
def dy(s):
    x=F(s); f=float(x); assert F(f)==x, f"{s} is not exactly representable"; return f
C_LO=dy(sys.argv[1]); C_HI=dy(sys.argv[2]); NC=int(sys.argv[3]); QN=dy(sys.argv[4]); E1=dy(sys.argv[5])
PP=int(sys.argv[6]) if len(sys.argv)>6 else 4   # [explicit-c2] p as 6th argument
SIGN=int(os.environ.get('SIGN','1'))            # [explicit-c2] odd p: SIGN=+1 certifies 0<q<=QN, SIGN=-1 certifies -QN<=q<0
assert PP>=4 and SIGN in (1,-1) and (PP%2==1 or SIGN==1), "even p: q<0 by evenness, run SIGN=1 only"
M.P=PP
NORD=8; TW=float(os.environ.get('TW','0.015625')); KSPL=float(os.environ.get('KSPL','4'))
MINW=1e-7; E_TOP=dy('853/1024'); assert E_TOP**2>0.6931471805599454; t00=time.time()
def log(*a): print(*a,flush=True)
log(f"# certnear_c p={PP} b=0 sign={SIGN:+d}: c in [{C_LO!r},{C_HI!r}] {NC} boxes, q in (0,{QN!r}], e>= {E1!r}, TM order {NORD}, tau width {TW}")
XS=np.linspace(0,QN,401)[1:]; XS[-1]=QN
def tq(t,clo,chi):
    M.set_c(IV(clo,chi)); return M.tau_quantities(IV(np.asarray(t,float)))
def find_tau(clo,chi):     # UNUSED (superseded by taurange.tau_range)
    # tau_L: e(tau_L).hi <= E1 ; tau_H: D(tau_H).lo > 0  (point tau, interval c)
    lo,hi=-3.0,3.0
    assert tq(lo,clo,chi)['e'].hi<=E1
    for _ in range(60):
        m=0.5*(lo+hi)
        if tq(m,clo,chi)['e'].hi<=E1: lo=m
        else: hi=m
    tL=lo
    lo,hi=tL,4.0
    assert tq(hi,clo,chi)['D'].lo>0 and tq(lo,clo,chi)['D'].hi<0
    for _ in range(60):
        m=0.5*(lo+hi)
        if tq(m,clo,chi)['D'].lo>0: hi=m
        else: lo=m
    return tL,hi
def D_jet(T):
    t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m
    C,A,S0,P=M.C,M.A,M.S0,M.P
    y2=(S0*u-(m*(float(P*(P-2))*(1.0-C)))/(2.0*S0))/(2.0+float(P)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C); Vy=1.0-(C/A)*(m*u)
    return ybar+Vy-2.0, ybar
def mono_check(tL,tH,clo,chi):
    """D'(tau)>0 and ybar>-1 on [tL,tH] x [clo,chi]; adaptive in tau and c."""
    todo=[(tL,tH,clo,chi)]; n=0; dmin=np.inf; ymin=np.inf
    while todo:
        a=np.array(todo); M.set_c(IV(a[:,2],a[:,3]))
        Dj,yb=D_jet(IV(a[:,0],a[:,1])); d1=Dj.c[1].lo; y0=yb.c[0].lo
        nxt=[]
        for i,(t0,t1,c0,c1) in enumerate(todo):
            if d1[i]>0 and y0[i]>-1: n+=1; dmin=min(dmin,d1[i]); ymin=min(ymin,y0[i]); continue
            assert t1-t0>1e-9, f"monotonicity check failed at tau=[{t0},{t1}] c=[{c0},{c1}]"
            if (t1-t0)>KSPL*(c1-c0): m=0.5*(t0+t1); nxt+=[(t0,m,c0,c1),(m,t1,c0,c1)]
            else: m=0.5*(c0+c1); nxt+=[(t0,t1,c0,m),(t0,t1,m,c1)]
        todo=nxt
    return n,dmin,ymin
def fit_path(tL,tH,c):
    def zm2(t):
        M.set_c(IV(c)); d=M.tau_quantities(IV(np.array([t]))); e=float(d['e'].mid()[0])
        h=0.02; P0,v0,_=pair.Psi(0.0,e,c,PP); out=[]
        for q in (h,-h):
            Pq,v,_=pair.Psi(q,e,c,PP,v0=v0); pr=pair.PairProblem(q,e,c,PP); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
        pr=pair.PairProblem(0,e,c,PP); z0=np.linalg.solve(pr.Lc.T,v0[:4])
        return float(((out[0][0]+out[1][0]-2*z0)/(2*h*h)).mean()), float(((out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)).mean())
    tg=np.linspace(tL,tH,9); return tg,np.array([zm2(t) for t in tg])
def check(B,tg,Z2):
    """B: (n,4) tau_lo,tau_hi,c_lo,c_hi.  Returns worst value of the q^4-normalised bound (must be <0) and kinds."""
    n=len(B); T=IV(B[:,0],B[:,1]); M.set_c(IV(B[:,2],B[:,3])); tc=T.mid()
    d,z0,z1,m0,m1,D1=M.path_coeffs(T)
    z2=np.interp(tc,tg,Z2[:,0]); m2=np.interp(tc,tg,Z2[:,1])
    q=TM.var(NORD,QN,(n,))
    if SIGN<0: q=-q                                   # [explicit-c2] q=-x, x in [0,QN]; coefficients below are in x
    zeta=[q*z1[i]+z0[i]+q.sqr()*IV(z2) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(m2) for i in range(4)]
    U=M.pair_upper(q,d['e'],zeta,mu)
    a2c=U.a[2].hi
    Db=M.tau_quantities(IV(B[:,1]))['D'].hi          # max of D over the box (D increasing in tau)
    Dl=M.tau_quantities(IV(B[:,0]))['D'].lo          # min of D over the box
    kind=np.where(Dl>0,'skip',np.where(Db<=0,'anal','cut'))
    a2a=np.where(Db<=0,iv.up(d['kappa'].lo*Db*0.5),0.0)   # kappa*D/2<=kappa_lo*Db/2 (Db<=0); 'cut': a2<=0 on D<=0 points
    A2=np.minimum(a2c,a2a)
    worst=np.full(n,-np.inf)
    for i in range(len(XS)):
        xl=XS[i-1] if i>0 else 0.0; xh=XS[i]; X=IV(xl,xh)
        v=np.where(A2<=0,A2/xh**2,np.inf)
        if PP%2==0: s=U.a[4]+U.a[6]*X.sqr()+U.a[8]*(X**4)+U.R*(X**5)
        else:   # [explicit-c2] odd p: U not even. a1=a3=0 is proved in ../ODD-COEF.md (reviewed 2026-12-10); a5,a7 kept.
            s=U.a[4]+U.a[5]*X+U.a[6]*X.sqr()+U.a[7]*(X**3)+U.a[8]*(X**4)+U.R*(X**5)
        worst=np.maximum(worst,iv.up(v+s.hi))
    worst=np.where(np.isnan(worst),np.inf,worst)
    if PP%2==1:          # [explicit-c2] sanity: computed enclosures of a1, a3 must contain 0, else the box fails
        for k in (1,3): worst=np.where((U.a[k].lo<=0)&(U.a[k].hi>=0),worst,np.inf)
    return worst,kind,d
ce=np.linspace(C_LO,C_HI,NC+1)
for j in range(NC+1): assert F(ce[j])==F(C_LO)+(F(C_HI)-F(C_LO))*j/NC, "c grid not exact"
tot=0; gworst=-np.inf; ncut=0
for jc in range(NC):
    clo,chi=float(ce[jc]),float(ce[jc+1]); ts=time.time()
    tL,tH,EHb=taurange.tau_range(clo,chi,E1)
    # tTop: e(tTop;c) >= E_TOP=853/1024 > sqrt(log 2) >= e_+(c) for all c in the box (Sigma_c(e)<=log2-e^2, THEOREM-EVEN 3.6)
    tTop=tH
    while tq(tTop,clo,chi)['e'].lo<E_TOP: tTop+=0.0625
    nm,dmin,ymin=mono_check(tL,tTop,clo,chi)       # D'>0 and ybar>-1 on [tL,tTop]: D<0 below tau_t(c), D>0 above
    tg,Z2=fit_path(tL,tH,0.5*(clo+chi))
    ed=list(np.arange(tL,tH,TW))+[tH]; ed=[x for x in ed if x<tH]+[tH]
    todo=[(ed[i],ed[i+1],clo,chi) for i in range(len(ed)-1)]; done=[]; minw=TW; it=0
    while todo:
        it+=1; B=np.array(todo)
        with np.errstate(all='ignore'):
            worst,kind,d=check(B,tg,Z2)
        nxt=[]
        for i,bx in enumerate(todo):
            if kind[i]=='skip': done.append(bx+('skip',0.0)); continue
            if worst[i]<0: done.append(bx+(str(kind[i]),worst[i])); continue
            t0,t1,c0,c1=bx
            if t1-t0<MINW and c1-c0<MINW: log(f"FAIL c=[{c0!r},{c1!r}] tau=[{t0!r},{t1!r}] worst={worst[i]:.3e} kind={kind[i]}"); raise SystemExit(1)
            if (t1-t0)>KSPL*(c1-c0): m=0.5*(t0+t1); nxt+=[(t0,m,c0,c1),(m,t1,c0,c1)]; minw=min(minw,m-t0)
            else: m=0.5*(c0+c1); nxt+=[(t0,t1,c0,m),(t0,t1,m,c1)]
        if os.environ.get('VERB','1')=='1': log(f"   pass {it}: {len(todo)} boxes, {len(nxt)//2} split, done {len(done)} ({time.time()-ts:.0f}s)")
        todo=nxt
        if it>40: log(f"FAIL too many splits c=[{clo},{chi}]"); raise SystemExit(1)
    # coverage: union of boxes = [tL,tH]x[clo,chi]  (area check with exact rationals)
    area=sum((F(b[1])-F(b[0]))*(F(b[3])-F(b[2])) for b in done)
    assert area==(F(tH)-F(tL))*(F(chi)-F(clo)), "coverage area mismatch"
    w=max([b[5] for b in done if b[4]!='skip'],default=-np.inf); gworst=max(gworst,w); tot+=len(done)
    nc=sum(1 for b in done if b[4]=='cut'); ncut+=nc
    M.set_c(IV(clo,chi)); eL=M.tau_quantities(IV(tL))['e']; eH=M.tau_quantities(IV(tH))['e']
    log(f"cbox {jc} c=[{clo!r},{chi!r}] tau=[{tL!r},{tH!r}] e(tau_L)<={eL.hi:.9f} E_t<={EHb:.9f} "
        f"tTop={tTop!r} monoboxes={nm} D'>={dmin:.3e} ybar>={ymin:.3f} boxes={len(done)} cut={nc} worst/q^4={w:+.3e} minw={minw:.1e} ({time.time()-ts:.0f}s, total {time.time()-t00:.0f}s)")
log(f"# DONE {NC} c-boxes, {tot} (tau,c)-boxes, {ncut} cut boxes, worst/q^4={gworst:+.4e}, {time.time()-t00:.0f}s")
