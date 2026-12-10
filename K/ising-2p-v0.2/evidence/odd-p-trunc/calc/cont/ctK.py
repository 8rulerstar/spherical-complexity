# ct3 (continuous (q,e)-box certificate of the truncated pair condition, (c,p)=(0.9,3)) with the minorant of
# ../../c-near-1/C-NEAR-1-v3.md 4.2 instead of ct3's adaptive tau:
#   l(k,m) = F(r*) + F'(r*)(m - r* k)/k* - tau (k - k*)^2,  tau >= u*^2/k*^2,  r* = 1+u*,  0 < u* <= 0.15
# satisfies l <= F(m/k) on D = {0<k<=9/2, 0<=m<=(9/2)k} (C-NEAR-1-v3 4.2 [증명]), so eps(l) = 0: no exact-rational
# branch and bound (cert.eps_cert) per tilt.  The proof only needs tau*k*^2 >= u*^2 (larger tau helps) and any constant
# <= F(r*) (smaller l stays a minorant); we use phis_e = cert.flow_poly(u*) <= f(u*) and the exact rational
# gp_e = u*^2/(2(1+u*)) = F'(r*).  The float coefficients (c0, beta, gam) used by ct3.UB differ from the exact l_e by
# rounding only; that difference is added to eps exactly as in ct3.make_tilt (|dc0| + |dbeta| RMAX KMAX + |dgam| KMAX).
# Everything else (UB, evalboxes, trial, splitting) is ct3's code, imported read-only.  FAIL lines are printed per strip.
# usage: python ctK.py EDGES(comma list) Q_HI RATIO QFLOOR QA_FILE     (as ct3.py);  CHK=n: cross-check eps_cert on n tilts
import os,sys,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np
import ct3, joint, cert, pair
from ct3 import TILTS, model, IV
from fractions import Fraction as F
c,p=0.9,3
def log(*a): print(*a,flush=True)
UMAX=F(15,100)
NCHK=int(os.environ.get('CHK','0')); chk=[]
def make_tilt(q,e):
    Pp,v,B,WW,n_,a,k,m=joint.plugin(q,e,c,p)
    u=m/k-1.0
    if not (0.0<u<=0.15):
        return ct3.make_tilt(q,e)                       # ct3's own choice (l=0 when there is no cost)
    uF=F(u); kF=F(k); rF=1+uF
    if not (0<uF<=UMAX): return ct3.make_tilt(q,e)
    tau=float(np.nextafter(u*u/(k*k),np.inf))
    while F(tau)*kF*kF<uF*uF: tau=float(np.nextafter(tau,np.inf))
    tF=F(tau)
    gpF=uF*uF/(2*(1+uF)); phF=cert.flow_poly(uF)
    be_e=gpF/kF; ga_e=-gpF*rF/kF+2*tF*kF; c0_e=phF-tF*kF*kF   # l_e = c0_e + be_e m + ga_e k - tau k^2
    beta=float(be_e); gam=float(ga_e); c0=float(c0_e)
    dl=abs(F(c0)-c0_e)+abs(F(beta)-be_e)*cert.RMAX*cert.KMAX+abs(F(gam)-ga_e)*cert.KMAX
    eps=float(np.nextafter(float(dl),np.inf))
    _,vt,nrm,_=joint.Psi_tilt(q,e,c,p,a,beta,gam,tau,v.copy())
    T=dict(a=np.array(a,float),beta=beta,gam=gam,tau=tau,c0=c0,eps=eps,v=vt,dual=1,q=q,e=e,u=u)
    if len(chk)<NCHK:
        # independent check of eps=0 with cert.eps_cert on the same l (its tolerance 1e-11 is an upper slack)
        epsC=cert.eps_cert(float(phF),float(gpF),float(rF),k,tau); chk.append(float(epsC))
        log(f"   CHK q={q:.5f} e={e:.10f} u={u:.4e} eps_cert={float(epsC):+.3e}")
    TILTS.append(T); return len(TILTS)-1
if __name__=="__main__":
    t00=time.time()
    es=[float(x) for x in sys.argv[1].split(',')]; Q_HI=float(sys.argv[2]); RAT=float(sys.argv[3]); QFLOOR=float(sys.argv[4])
    MAXIT=int(os.environ.get('MAXIT','40'))
    qa=np.load(sys.argv[5]); te=model.tau_quantities(IV(qa[0],qa[1]))['e']
    NS=len(es)-1
    log(f"# ctK (C-NEAR-1-v3 4.2 minorant, eps=rounding only) c=0.9 p=3: e edges {es}, q up to {Q_HI}, ratio {RAT}, q floor {QFLOOR}, prefixes {sys.argv[5]}")
    from cf3_helpers import tau_of_e
    worst=np.inf; nbox=0; fails=[]; gaps=[]
    GAPSTOP=os.environ.get('GAPSTOP')=='1'; GAPMC=float(os.environ.get('GAPMC','0'))
    GAPW=float(os.environ.get('GAPW','0.03')); GAPE=float(os.environ.get('GAPE','5e-7'))   # gap-box size: q-width/q, e-width
    for s in range(NS):
        el,eh=es[s],es[s+1]; ts=time.time(); nf0=len(fails); ng0=len(gaps)
        hit=(te.hi>=el)&(te.lo<=eh)
        assert hit.any() and te.lo[hit].min()<=el and te.hi[hit].max()>=eh, "cn3 tau-boxes do not cover the strip"
        Q_LO=max(QFLOOR,float(qa[3][hit].min()))
        qe=[Q_LO]
        while qe[-1]<Q_HI: qe.append(min(Q_HI,qe[-1]*RAT))
        todo=[]; nt0=len(TILTS)
        for i in range(len(qe)-1):
            tid=make_tilt(0.5*(qe[i]+qe[i+1]),0.5*(el+eh)); todo.append((qe[i],qe[i+1],el,eh,tid,0))
        nb=0; it=0; swl=np.inf
        while todo:
            it+=1; B=np.array([t[:4] for t in todo]); tids=[t[4] for t in todo]; TR=np.zeros((len(todo),9))
            for i,(ql,qh,a,b,tid,fr) in enumerate(todo):
                qc=0.5*(ql+qh); ec=0.5*(a+b); T=TILTS[tid]
                t0,mu0,v,nrm=ct3.trial(qc,ec,T,T['v']); TR[i,:4]=t0; TR[i,4:8]=mu0; TR[i,8]=tau_of_e(ec)
            with np.errstate(all='ignore'):
                lb,AQ,AE,MC,_=ct3.evalboxes(B,tids,TR)
            nxt=[]
            for i,(ql,qh,a,b,tid,fr) in enumerate(todo):
                if lb[i]>0: nb+=1; worst=min(worst,lb[i]); swl=min(swl,lb[i]); continue
                if it>=MAXIT or (qh-ql<1e-9 and b-a<1e-10):
                    fails.append((ql,qh,a,b,lb[i])); continue
                ntid=tid
                if GAPSTOP and MC[i]<=GAPMC:
                    # centre enclosure itself not positive: if the tilt was already made at this box's centre, splitting
                    # cannot help (UB centre width ~2.6e-10 near E_t, CERT-CONT-MB.md); record as a gap box, do not split
                    T_=TILTS[tid]
                    if T_.get('ctr')!=(ql,qh,a,b):
                        ntid=make_tilt(0.5*(ql+qh),0.5*(a+b)); TILTS[ntid]['ctr']=(ql,qh,a,b)
                        nxt.append((ql,qh,a,b,ntid,0)); continue
                    if qh-ql<=GAPW*ql and b-a<=GAPE: gaps.append((ql,qh,a,b,MC[i])); continue
                    if (b-a)/GAPE>(qh-ql)/(GAPW*ql): m=0.5*(a+b); nxt+=[(ql,qh,a,m,tid,1),(ql,qh,m,b,tid,1)]
                    else: m=0.5*(ql+qh); nxt+=[(ql,m,a,b,tid,1),(m,qh,a,b,tid,1)]
                    continue
                if MC[i]<=0 and fr>=1: ntid=make_tilt(0.5*(ql+qh),0.5*(a+b)); fr=0
                if not (AE[i]>AQ[i]): m=0.5*(ql+qh); nxt+=[(ql,m,a,b,ntid,fr+1),(m,qh,a,b,ntid,fr+1)]
                else: m=0.5*(a+b); nxt+=[(ql,qh,a,m,ntid,fr+1),(ql,qh,m,b,ntid,fr+1)]
            todo=nxt
            if os.environ.get('VERB')=='1': log(f"   it {it}: {len(todo)} left, certified {nb}, tilts {len(TILTS)} ({time.time()-ts:.0f}s)")
        nbox+=nb
        log(f"strip {s} e=[{el!r},{eh!r}] q=[{Q_LO:.6f},{Q_HI}] boxes={nb} new_tilts={len(TILTS)-nt0} fails_strip={len(fails)-nf0} fails_total={len(fails)} min_lb_strip={swl:.3e} max_eps={max(T['eps'] for T in TILTS):.2e} ({time.time()-ts:.0f}s, total {time.time()-t00:.0f}s)")
        for f_ in fails[nf0:nf0+20]: log(f"FAIL q=[{f_[0]!r},{f_[1]!r}] e=[{f_[2]!r},{f_[3]!r}] lb={f_[4]:.3e}")
        if GAPSTOP:
            G_=gaps[ng0:]
            log(f"gaps strip {s}: {len(G_)} boxes" + (f", q in [{min(g[0] for g in G_)!r},{max(g[1] for g in G_)!r}], max centre M {max(g[4] for g in G_):.3e}" if G_ else ""))
            for g in G_: log(f"GAP q=[{g[0]!r},{g[1]!r}] e=[{g[2]!r},{g[3]!r}] Mc={g[4]:.3e}")
    if chk: log(f"# CHK eps_cert over {len(chk)} tilts: max {max(chk):+.3e}")
    log(f"# DONE {NS} strips, {nbox} boxes certified, {len(fails)} failed boxes, {len(TILTS)} tilts, smallest certified lower bound {worst:.3e}, {time.time()-t00:.0f}s")
