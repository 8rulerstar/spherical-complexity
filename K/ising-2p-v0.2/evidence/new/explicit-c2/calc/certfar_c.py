# Interval certificate, far overlaps, with c as a third jet variable (p=4, b=0).  Copy of ../../certify-even/calc/cert_far.py
# with: c a variable (3-variable order-2 interval jets in (q,e,c)), exact dyadic literals, chord lower bound for Sigma
# (modelc.sigma_lower_chord, no 1/(1-c)), and e-range per c-box [E1, E_H(cbox)] where E_H >= E_t(c) for every c in the box.
#  (a) q in [QA, q1(strip)]: 2*LBSigma - UB > 0 on (q,e,c)-boxes (second-order Taylor form, ../../certify-even/PROOF.md sec.6);
#  (b) q in [q1, 1): Psi <= Sigma + H((1-q)/2) and H((1-q1)/2) < min LBSigma over the (e,c) strip (PROOF.md sec.7).
# Trials come from floating-point saddles at the box centre (second-moment/calc/pair.py); any trial is valid.
# usage: python certfar_c.py C_LO C_HI NC QA E1 > ../logs/far_<tag>.log   (dyadic "a/b" arguments)
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, iv, modelc as M, pair, taurange
from fractions import Fraction as F
from iv import IV
from jet import Jet, idx
from scipy.special import ndtr
def dy(s):
    x=F(s); f=float(x); assert F(f)==x, f"{s} is not exactly representable"; return f
C_LO=dy(sys.argv[1]); C_HI=dy(sys.argv[2]); NC=int(sys.argv[3]); QA=dy(sys.argv[4]); E1=dy(sys.argv[5])
ESTRIP=float(os.environ.get('ESTRIP','0.004')); VERB=os.environ.get('VERB','1')=='1'; QREL=40.0
p=int(sys.argv[6]) if len(sys.argv)>6 else 4   # [explicit-c2] p as 6th argument
SIGN=int(os.environ.get('SIGN','1'))          # [explicit-c2] odd p: SIGN=-1 certifies q in [-q1,-QA] (q<=-q1 by the endpoint bound, H symmetric)
assert p>=4 and SIGN in (1,-1) and (p%2==1 or SIGN==1), "even p: q<0 by evenness, run SIGN=1 only"
M.P=p
def S0f(c): return np.sqrt(c+(1-c)*p/2)        # [explicit-c2] float sqrt(xi'(1)) (trial points only; was sqrt(2-c))
t00=time.time()
def log(*a): print(*a,flush=True)
log(f"# certfar_c p={p} b=0 sign={SIGN:+d}: c in [{C_LO!r},{C_HI!r}] {NC} boxes, q from {QA!r}, e from {E1!r}, strip width ~{ESTRIP}")
L3,POS3,_=idx(3,2)
I1=[POS3[(1,0,0)],POS3[(0,1,0)],POS3[(0,0,1)]]
I2={(a,b):POS3[tuple(int(k==a)+int(k==b) for k in range(3))] for a in range(3) for b in range(a,3)}
L2,POS2,_=idx(2,2)
# ---- float helpers (trial points only) ----
def mills(t): return np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t)
def e_of_tau(t,c):
    m=mills(t); u=t+m; S=S0f(c); R=S*u
    y2=(R-p*(p-2)*(1-c)*m/(2*S))/(2+p*(1-c)/c); k=m*(p-2)/(2*S)+y2/c; return y2+(1-c)*k,k
def tau_of_e(e,c):
    lo,hi=-3.0,4.0
    for _ in range(60):
        mid=0.5*(lo+hi)
        if e_of_tau(mid,c)[0]<e: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
def tau_of_u(u):
    lo,hi=-30.0,30.0
    for _ in range(70):
        mid=0.5*(lo+hi)
        if mid+mills(mid)<u: lo=mid
        else: hi=mid
    return lo,hi
def chord_taus(elo,ehi,clo,chi,kp):
    us=[(2*e+(p-2)*(1-c)*kp)/S0f(c) for e in (elo,ehi) for c in (clo,chi)]
    pad=1e-9+1e-3*(max(us)-min(us))
    return tau_of_u(min(us)-pad)[0], tau_of_u(max(us)+pad)[1]
def find_tau(clo,chi):     # UNUSED (superseded by taurange.tau_range; old whole-box version, see EXPLICIT-C.md 6)
    def tq(t): M.set_c(IV(clo,chi)); return M.tau_quantities(IV(np.asarray(t,float)))
    lo,hi=-3.0,3.0
    for _ in range(60):
        m=0.5*(lo+hi)
        if tq(m)['e'].hi<=E1: lo=m
        else: hi=m
    tL=lo; lo,hi=tL,4.0
    for _ in range(60):
        m=0.5*(lo+hi)
        if tq(m)['D'].lo>0: hi=m
        else: lo=m
    return tL,hi,tq(hi)['e'].hi
def Hbin(d):
    D=IV(d); return -(D*iv.log(D)+(1.0-D)*iv.log(1.0-D))
def trial(q,e,c,v0):
    Pv,v,nrm=pair.Psi(q,e,c,p,v0=v0)
    pr=pair.PairProblem(q,e,c,p); return np.linalg.solve(pr.Lc.T,v[:4]),v[4:],v,nrm
def psi0_start(e,c):
    t=tau_of_e(e,c); m=mills(t); R=S0f(c)*(t+m); pr=pair.PairProblem(0.0,e,c,p)
    z=np.linalg.solve(pr.Lc,np.full(4,R/2)-pr.mean); return np.concatenate([z,np.full(4,-m)])
def evalboxes(B,TR):
    """B: (n,6) q_lo,q_hi,e_lo,e_hi,c_lo,c_hi; TR: (n,11) zeta(4),mu(4),kp,ta,tb. Rigorous lower bound of M over boxes."""
    ctr=[0.5*(B[:,2*i]+B[:,2*i+1]) for i in range(3)]
    zeta=[IV(TR[:,i]) for i in range(4)]; mu=[IV(TR[:,4+i]) for i in range(4)]; kp=TR[:,8]; ta=TR[:,9]; tb=TR[:,10]
    out=[]
    for bx in ((ctr[0],ctr[0],ctr[1],ctr[1],ctr[2],ctr[2]),tuple(B[:,i] for i in range(6))):
        Q=Jet.var(0,IV(bx[0],bx[1]),3,2)
        if SIGN<0: Q=-Q                                # [explicit-c2] q=-x, box in x
        E=Jet.var(1,IV(bx[2],bx[3]),3,2); Cj=Jet.var(2,IV(bx[4],bx[5]),3,2)
        M.set_c(Cj)
        Mv=2.0*M.sigma_lower_chord(E,kp,ta,tb)-M.pair_upper(Q,E,zeta,mu)
        out.append(Mv)
    Mc,Mb=out
    dl=[]
    for i in range(3):
        d=IV(B[:,2*i])-IV(ctr[i]); dl.append(IV(d.lo,(IV(B[:,2*i+1])-IV(ctr[i])).hi))
    lb=Mc.c[0]
    for i in range(3): lb=lb+Mc.c[I1[i]]*dl[i]
    contrib=[np.zeros(len(B)) for _ in range(3)]
    for i in range(3):
        contrib[i]+=(Mc.c[I1[i]].abs()*dl[i].abs()).hi
        for j in range(i,3):
            t=Mb.c[I2[(i,j)]]*(dl[i].sqr() if i==j else dl[i]*dl[j]); lb=lb+t
            if i==j: contrib[i]+=np.maximum(0,-t.lo)
            else: contrib[i]+=0.5*t.abs().hi; contrib[j]+=0.5*t.abs().hi
    return lb.lo, contrib
def strip_Smin(el,eh,cl,chh):
    """min over the (e,c) strip of the Sigma lower bound (2-variable order-2 Taylor form)."""
    ec=0.5*(el+eh); cc=0.5*(cl+chh); t=tau_of_e(ec,cc); kp=e_of_tau(t,cc)[1]; ta,tb=chord_taus(el,eh,cl,chh,kp)
    res=[]
    for bx in ((ec,ec,cc,cc),(el,eh,cl,chh)):
        E=Jet.var(0,IV(bx[0],bx[1]),2,2); Cj=Jet.var(1,IV(bx[2],bx[3]),2,2); M.set_c(Cj)
        res.append(M.sigma_lower_chord(E,np.array(kp),np.array(ta),np.array(tb)))
    Lc,Lb=res
    de=IV(el)-IV(ec); de=IV(de.lo,(IV(eh)-IV(ec)).hi); dc=IV(cl)-IV(cc); dc=IV(dc.lo,(IV(chh)-IV(cc)).hi)
    v=Lc.c[0]+Lc.c[POS2[(1,0)]]*de+Lc.c[POS2[(0,1)]]*dc+Lb.c[POS2[(2,0)]]*de.sqr()+Lb.c[POS2[(1,1)]]*de*dc+Lb.c[POS2[(0,2)]]*dc.sqr()
    return float(np.min(v.lo))
ce=np.linspace(C_LO,C_HI,NC+1)
for j in range(NC+1): assert F(ce[j])==F(C_LO)+(F(C_HI)-F(C_LO))*j/NC, "c grid not exact"
tot=0; gworst=np.inf
for jc in range(NC):
    clo,chi=float(ce[jc]),float(ce[jc+1]); cc=0.5*(clo+chi); tsc=time.time()
    tL,tH,EH=taurange.tau_range(clo,chi,E1)
    E_HI=float(iv.up(EH)); ns=max(1,int(np.ceil((E_HI-E1)/ESTRIP)))
    es=np.linspace(E1,E_HI,ns+1); es[0]=E1; es[-1]=E_HI
    nbc=0; wc=np.inf; q1max=0; smin_c=np.inf
    for s in range(ns):
        el,eh=float(es[s]),float(es[s+1]); ecs=0.5*(el+eh)
        Smin=strip_Smin(el,eh,clo,chi)
        if not Smin>0: log(f"FAIL cbox {jc} strip [{el},{eh}] Sigma lower bound {Smin}"); raise SystemExit(1)
        smin_c=min(smin_c,Smin)
        lo,hi=1e-12,0.5
        for _ in range(80):
            m=0.5*(lo+hi)
            if Hbin(m).hi<Smin: lo=m
            else: hi=m
        delta=lo; q1=float(iv.up(1.0-2*delta)); assert Hbin(delta).hi<Smin; q1max=max(q1max,q1)
        P0,v,_=pair.Psi(0.0,ecs,cc,p,v0=psi0_start(ecs,cc)); qq=0.0; path=[(0.0,v.copy())]
        while qq<q1:
            st=min(0.0025,max((1-qq)/8,1e-6)); qq=min(qq+st,q1); _,v,_=pair.Psi(SIGN*qq,ecs,cc,p,v0=v); path.append((qq,v.copy()))
        pq=np.array([x for x,_ in path])
        edges=[QA]; x=QA
        while x<q1:
            x=min(q1,x+min(0.01,(1-x)/QREL)); edges.append(x)
        todo=[(edges[i],edges[i+1],el,eh,clo,chi) for i in range(len(edges)-1)]; it=0; nb=0; done_vol=F(0); nskip=0; EHC={}
        while todo:
            it+=1; B=np.array(todo); TR=np.zeros((len(todo),11))
            for i,(ql,qh,a,b,c0,c1) in enumerate(todo):
                qc=0.5*(ql+qh); ec=0.5*(a+b); c_=0.5*(c0+c1); j=int(np.argmin(np.abs(pq-qc)))
                z,mm,_,_=trial(SIGN*qc,ec,c_,path[j][1]); TR[i,:4]=z; TR[i,4:8]=mm
                t=tau_of_e(ec,c_); kp=e_of_tau(t,c_)[1]; TR[i,8]=kp; TR[i,9],TR[i,10]=chord_taus(a,b,c0,c1,kp)
            with np.errstate(all='ignore'):
                lb,CT=evalboxes(B,TR)
            nxt=[]
            for i,bx in enumerate(todo):
                if lb[i]>0:
                    nb+=1; wc=min(wc,lb[i]); done_vol+=(F(bx[1])-F(bx[0]))*(F(bx[3])-F(bx[2]))*(F(bx[5])-F(bx[4])); continue
                ql,qh,a,b,c0,c1=bx
                # irrelevant box: e > E_t(c) for every point (EH(c0,c1) >= E_t(c) on [c0,c1], taurange.py)
                if (c0,c1) not in EHC: EHC[(c0,c1)]=taurange.tau_range(c0,c1,E1,4)[2]
                if a>EHC[(c0,c1)]:
                    nskip+=1; done_vol+=(F(bx[1])-F(bx[0]))*(F(bx[3])-F(bx[2]))*(F(bx[5])-F(bx[4])); continue
                if qh-ql<1e-9 and b-a<1e-9 and c1-c0<1e-9: log(f"FAIL q=[{ql!r},{qh!r}] e=[{a!r},{b!r}] c=[{c0!r},{c1!r}] lb={lb[i]:.3e}"); raise SystemExit(1)
                k=int(np.argmax([CT[0][i],CT[1][i],CT[2][i]]))
                if not np.isfinite(lb[i]): k=int(np.argmax([qh-ql,(b-a)*4,(c1-c0)*4]))
                lo_,hi_=bx[2*k],bx[2*k+1]; m=0.5*(lo_+hi_)
                b1=list(bx); b2=list(bx); b1[2*k+1]=m; b2[2*k]=m; nxt+=[tuple(b1),tuple(b2)]
            todo=nxt
            if VERB and it>=4: log(f"    it {it}: {len(todo)} boxes left, passed {nb}, skipped {nskip} ({time.time()-tsc:.0f}s)")   # [explicit-c2] progress in slow strips
            if it>60: log(f"FAIL too many splits cbox {jc} strip {s}"); raise SystemExit(1)
        assert done_vol==(F(q1)-F(QA))*(F(eh)-F(el))*(F(chi)-F(clo)), "coverage volume mismatch"
        nbc+=nb
        if VERB: log(f"  strip {s} e=[{el!r},{eh!r}] Smin={Smin:.4e} q1={q1:.6f} boxes={nb} skipped(e>E_t)={nskip} its={it} ({time.time()-tsc:.0f}s)")
    tot+=nbc; gworst=min(gworst,wc)
    log(f"cbox {jc} c=[{clo!r},{chi!r}] e=[{E1!r},{E_HI!r}] strips={ns} Smin>={smin_c:.4e} q1<={q1max:.6f} boxes={nbc} min_lb={wc:.3e} ({time.time()-tsc:.0f}s, total {time.time()-t00:.0f}s)")
log(f"# DONE {NC} c-boxes, {tot} boxes, smallest certified lower bound {gworst:.3e}, {time.time()-t00:.0f}s")
