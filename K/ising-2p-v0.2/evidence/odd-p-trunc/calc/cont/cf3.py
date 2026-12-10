# p=3 copy of certify-even/calc/cert_far.py (untruncated pair condition Psi<2Sigma on (q,e)-boxes + endpoint Psi<=Sigma+H),
# changes: (c,p)=(0.9,3) through m3.py, S0=sqrt(1.05), and a SIGN argument: q in sg*[QA, q1]  (p odd: no q -> -q symmetry).
# The endpoint bound Psi <= Sigma + H((1-|q|)/2) (certify-even PROOF.md sec.7) does not use the sign of q.
# usage: python cf3.py E_LO E_HI n_strips QA SIGN tag > ../../logs/cont_far_<tag>.log
# Interval certificate, overlaps q in [QA, 1):  for e in [E_LO, E_HI],
#  (a) q in [QA, q1(strip)]: 2*LBSigma(e) - UB(q,e) > 0 on (q,e)-boxes, second-order Taylor form with interval jets;
#  (b) q in [q1, 1): Psi <= H((1-q)/2) + Sigma(e) and H((1-q1)/2) < min_strip LBSigma  (PROOF.md sec.5).
# Trials (zeta, mu, tau1) come from floating-point saddles (second-moment/calc/pair.py); any trial is valid.
# usage: python cert_far.py E_LO E_HI n_strips QA tag > ../logs/cert_far_<tag>.log
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import m3
import numpy as np, iv, pair, core
from m3 import model
from iv import IV
from jet import Jet
c,p=0.9,3
QREL=float(os.environ.get('QREL','40')); E_LO=float(sys.argv[1]); E_HI=float(sys.argv[2]); NS=int(sys.argv[3]); QA=float(sys.argv[4]); SG=float(sys.argv[5])
t00=time.time(); VERB=os.environ.get("VERB")=="1"
def log(*a): print(*a,flush=True)
log(f"# cf3 c=0.9 p=3 b=0: e in [{E_LO!r},{E_HI!r}] {NS} strips, |q| from {QA}, sign {SG:+.0f}")
from scipy.special import ndtr
SQ=np.sqrt(1.05)
def _e_of_tau(t):
    m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t); u=t+m; R=SQ*u
    y2=(R-p*(p-2)*(1-c)*m/(2*SQ))/(2+p*(1-c)/c); yp=(1-c)*(m*(p-2)/(2*SQ)+y2/c); return y2+yp,m,R
def tau_of_e(e):
    lo,hi=-3.0,4.0
    for _ in range(60):
        mid=0.5*(lo+hi)
        if _e_of_tau(mid)[0]<e: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
def psi0_start(e):
    t=tau_of_e(e); _,m,R=_e_of_tau(t); pr=pair.PairProblem(0.0,e,c,p)
    z=np.linalg.solve(pr.Lc,np.full(4,R/2)-pr.mean); return np.concatenate([z,np.full(4,-m)])
def Hbin(d):  # interval binary entropy, d in (0,1/2]
    D=IV(d); return -(D*iv.log(D)+(1.0-D)*iv.log(1.0-D))
def trial(q,e,v0):
    P,v,nrm=pair.Psi(q,e,c,p,v0=v0)
    pr=pair.PairProblem(q,e,c,p); return np.linalg.solve(pr.Lc.T,v[:4]),v[4:],v,nrm
def evalboxes(B,TR):
    """B: array (n,4) q_lo,q_hi,e_lo,e_hi ; TR: (n,9) zeta(4),mu(4),tau1.  Returns rigorous lower bound of M over boxes."""
    B=B.copy()
    if SG<0: B[:,[0,1]]=-B[:,[1,0]]
    qc=0.5*(B[:,0]+B[:,1]); ec=0.5*(B[:,2]+B[:,3])
    zeta=[IV(TR[:,i]) for i in range(4)]; mu=[IV(TR[:,4+i]) for i in range(4)]; t1=TR[:,8]
    out=[]
    for (ql,qh,el,eh) in ((qc,qc,ec,ec),(B[:,0],B[:,1],B[:,2],B[:,3])):
        Q=Jet.var(0,IV(ql,qh),2,2); E=Jet.var(1,IV(el,eh),2,2)
        M=2.0*model.sigma_lower(E,t1)-model.pair_upper(Q,E,zeta,mu)
        out.append(M)
    Mc,Mb=out
    dq=IV(B[:,0])-IV(qc); dq=IV(dq.lo,(IV(B[:,1])-IV(qc)).hi); de=IV(B[:,2])-IV(ec); de=IV(de.lo,(IV(B[:,3])-IV(ec)).hi)
    lb=Mc.c[0]+Mc.c[1]*dq+Mc.c[2]*de+Mb.c[3]*dq.sqr()+Mb.c[4]*dq*de+Mb.c[5]*de.sqr()
    # deficit attributable to each direction (for the splitting rule)
    aq=(Mc.c[1].abs()*dq.abs()).hi+np.maximum(0,-(Mb.c[3]*dq.sqr()).lo)+0.5*(Mb.c[4]*dq*de).abs().hi
    ae=(Mc.c[2].abs()*de.abs()).hi+np.maximum(0,-(Mb.c[5]*de.sqr()).lo)+0.5*(Mb.c[4]*dq*de).abs().hi
    return lb.lo, aq, ae
es=np.linspace(E_LO,E_HI,NS+1)
tot_boxes=0; worst=np.inf
for s in range(NS):
    el,eh=es[s],es[s+1]; ecs=0.5*(el+eh); ts=time.time()
    # endpoint: Sigma lower bound over the strip (univariate Taylor form in e)
    tau1=tau_of_e(ecs)
    Ec=Jet.var(0,IV(ecs),1,2); Eb=Jet.var(0,IV(el,eh),1,2)
    Lc=model.sigma_lower(Ec,np.array(tau1)); Lb=model.sigma_lower(Eb,np.array(tau1))
    dE=IV(el-ecs,eh-ecs); dE=IV(min(dE.lo,iv.dn(el-ecs)),max(dE.hi,iv.up(eh-ecs)))
    Smin=float((Lc.c[0]+Lc.c[1]*dE+Lb.c[2]*dE.sqr()).lo)
    if Smin<=0: log(f"strip {s} [{el:.6f},{eh:.6f}]: Sigma lower bound {Smin:.3e} <= 0, skip"); continue
    lo,hi=1e-12,0.5
    for _ in range(80):
        m=0.5*(lo+hi)
        if Hbin(m).hi<Smin: lo=m
        else: hi=m
    delta=lo; q1=float(iv.up(1.0-2*delta))   # rounded UP so that (1-q)/2<=delta for q>=q1
    assert Hbin(delta).hi<Smin
    # saddles along the strip center by continuation
    P0,v,_=pair.Psi(0.0,ecs,c,p,v0=psi0_start(ecs)); qq=0.0; path=[(0.0,v.copy())]
    while qq<q1:
        st=min(0.0025,max((1-qq)/8,1e-6)); qq=min(qq+st,q1); P,v,nrm=pair.Psi(SG*qq,ecs,c,p,v0=v); path.append((qq,v.copy()))
    pq=np.array([x for x,_ in path])
    # initial boxes in q: geometric near 1
    edges=[QA]; x=QA
    while x<q1:
        x=min(q1,x+min(0.01,(1-x)/QREL)); edges.append(x)
    todo=[(edges[i],edges[i+1],el,eh) for i in range(len(edges)-1)]
    nb=0; it=0
    while todo:
        it+=1; B=np.array(todo); TR=np.zeros((len(todo),9))
        for i,(ql,qh,a,b) in enumerate(todo):
            qc=0.5*(ql+qh); ec=0.5*(a+b); j=int(np.argmin(np.abs(pq-qc)))
            z,m,_,nrm=trial(SG*qc,ec,path[j][1]); TR[i,:4]=z; TR[i,4:8]=m; TR[i,8]=tau1 if ec==ecs else tau_of_e(ec)
        with np.errstate(all='ignore'):
            lb,AQ,AE=evalboxes(B,TR)
        nxt=[]
        for i,(ql,qh,a,b) in enumerate(todo):
            if lb[i]>0: nb+=1; worst=min(worst,lb[i]); continue
            if qh-ql<1e-9 and b-a<1e-9:
                log(f"FAIL |q|=[{ql!r},{qh!r}] e=[{a!r},{b!r}] lb={lb[i]:.3e}"); raise SystemExit
            # split the longer side in relative units (q-width vs e-width*4)
            if not (AE[i]>AQ[i]) : m=0.5*(ql+qh); nxt+=[(ql,m,a,b),(m,qh,a,b)]
            else: m=0.5*(a+b); nxt+=[(ql,qh,a,m),(ql,qh,m,b)]
        todo=nxt
        if VERB: log(f"   it {it}: {len(todo)} boxes left, certified {nb}, min q-width {min([b[1]-b[0] for b in todo],default=0):.2e} q-hist {np.histogram([b[0] for b in todo],bins=[0,0.4,0.6,0.8,0.9,0.95,0.98,0.99,0.995,1])[0].tolist() if todo else []}")
        if it>60: log("too many splits"); raise SystemExit
    tot_boxes+=nb
    log(f"strip {s} sign {SG:+.0f} e=[{el:.7f},{eh:.7f}] Smin={Smin:.5e} q1={q1:.8f} boxes={nb} min_lb={worst:.3e} ({time.time()-ts:.0f}s, total {time.time()-t00:.0f}s)")
log(f"# DONE {NS} strips, {tot_boxes} boxes, smallest certified lower bound {worst:.3e}, {time.time()-t00:.0f}s")
