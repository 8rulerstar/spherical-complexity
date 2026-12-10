# Interval certificate for the low-energy end e in [E_LO, E_HI] (just above the zero e_- of Sigma), (c,p)=(0.9,4), b=0.
# Same bound as cert_far.py (PROOF.md sec.4 UB, sec.6 box test, sec.7 endpoint), but evaluated in the variable d=1-q
# with the cancellations of the q->1 limit removed EXACTLY:
#   C = Gamma_tt - Gamma_tS Gamma_St / V_S - Gamma_tD Gamma_Dt / V_D,  S=(E+E')/2, D=(E-E')/2, Cov(S,D)=0,
#   V_S=(1/2+xi)/2, V_D=(1/2-xi)/2.  Every entry of C/w_a (a = block of the row) and of Gamma_tS/(V_S w_a) is a rational
#   function of d with rational coefficients; its numerator and denominator are computed exactly (Fraction polynomials)
#   and the common powers of d are divided out before any interval evaluation.  Likewise 1-|r| = (A-xi'(q))/A = d*P(d).
#   Phi2 near r=+-1 uses the algebraically identical forms k-rh = (k-sh) + s(1-|r|)h, h^2-2rhk+k^2 = (h-sk)^2 + 2s(1-|r|)hk
#   (s = sign r), so no difference of nearly equal numbers is formed in interval arithmetic.
# usage: python cert_low.py E_LO E_HI n_strips QA tag [geom]   ("geom": strips geometric towards E_LO)
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc')); sys.path.insert(0,os.path.join(HERE,'../../annealed/calc'))
import numpy as np, iv, model, pair
from fractions import Fraction as F
from iv import IV
from jet import Jet
c,p=0.9,4

# ---------------- exact polynomials in d (q=1-d), Fraction coefficients ----------------
class Pl:
    def __init__(s,a): s.a=[F(x) for x in a]; s._trim()
    def _trim(s):
        while len(s.a)>1 and s.a[-1]==0: s.a.pop()
    def __add__(s,o):
        o=o if isinstance(o,Pl) else Pl([o]); n=max(len(s.a),len(o.a))
        return Pl([(s.a[i] if i<len(s.a) else 0)+(o.a[i] if i<len(o.a) else 0) for i in range(n)])
    __radd__=__add__
    def __neg__(s): return Pl([-x for x in s.a])
    def __sub__(s,o): return s+(-(o if isinstance(o,Pl) else Pl([o])))
    def __rsub__(s,o): return Pl([o])-s
    def __mul__(s,o):
        if not isinstance(o,Pl): return Pl([x*F(o) for x in s.a])
        r=[F(0)]*(len(s.a)+len(o.a)-1)
        for i,x in enumerate(s.a):
            for j,y in enumerate(o.a): r[i+j]+=x*y
        return Pl(r)
    __rmul__=__mul__
    def __pow__(s,n):
        r=Pl([1])
        for _ in range(n): r=r*s
        return r
    def val(s):   # order of vanishing at d=0
        for i,x in enumerate(s.a):
            if x!=0: return i
        return 10**9
    def shift(s,m): assert all(x==0 for x in s.a[:m]); return Pl(s.a[m:])
    def fl(s,d): return sum(float(x)*d**i for i,x in enumerate(s.a))

CF=F(9,10); COMPS=((2,CF),(p,1-CF))
Qp=Pl([1,-1]); W=[Pl([1,F(-1,2)]),Pl([0,F(1,2)])]; SGN=[1,-1]
A_F=sum(ck*F(k,2) for k,ck in COMPS)
XI=sum((Qp**k)*(ck/2) for k,ck in COMPS); XI1=sum((Qp**(k-1))*(ck*F(k,2)) for k,ck in COMPS)
Gtt=[[Pl([0])]*4 for _ in range(4)]; gE=[Pl([0])]*4; gEp=[Pl([0])]*4
for k,ck in COMPS:
    f1_1=ck*F(k,2); f2_1=ck*F(k*(k-1),2); f1_q=(Qp**(k-1))*(ck*F(k,2)); f2_q=(Qp**(k-2))*(ck*F(k*(k-1),2))
    K=[[None]*4 for _ in range(4)]
    for a in range(2):
        for b in range(2):
            hh=W[a]*W[b]*f2_1+(W[a]*f1_1 if a==b else Pl([0]))
            hp=W[a]*W[b]*f2_q*(SGN[a]*SGN[b])+(W[a]*f1_q*SGN[a] if a==b else Pl([0]))
            K[a][b]=hh; K[2+a][2+b]=hh; K[a][2+b]=hp; K[2+b][a]=hp
    for i in range(4):
        for j in range(4): Gtt[i][j]=Gtt[i][j]+K[i][j]
        gE[i]=gE[i]+(K[i][0]+K[i][1])*F(1,k); gEp[i]=gEp[i]+(K[i][2]+K[i][3])*F(1,k)
VS=(XI+F(1,2))*F(1,2); VD=(F(1,2)-XI)*F(1,2)
gS=[(gE[i]+gEp[i])*F(1,2) for i in range(4)]; gD=[(gE[i]-gEp[i])*F(1,2) for i in range(4)]
BLK=[0,1,0,1]                       # block (+/-) of t index (h+,h-,h'+,h'-)
def red(num,den):
    m=num.val()-den.val(); assert m>=0, "negative order"
    v=den.val(); return (m,num.shift(num.val()) if num.val()<10**9 else Pl([0]),den.shift(v))
# Ct[i][j] = C_ij / w_{blk(i)} ;  mt[i] = (Gamma_tS)_i/(V_S w_{blk(i)})  (times e gives m_c/w)
CT=[[red(Gtt[i][j]*VS*VD-gS[i]*gS[j]*VD-gD[i]*gD[j]*VS, VS*VD*W[BLK[i]]) for j in range(4)] for i in range(4)]
MT=[red(gS[i],VS*W[BLK[i]]) for i in range(4)]
OMR=red(A_F-XI1,Pl([A_F]))          # 1-|r| = d^1 * P(d)/A
GCONST=red(Pl([-1]),VS*2)           # coefficient of e^2:  -1/(1/2+xi)
assert OMR[0]==1

def _ivF(x): return iv.const(x)
def pol_jet(P,D):
    """Horner evaluation of exact polynomial P in jet D (coefficients enclosed)."""
    r=None
    for x in reversed(P.a):
        cx=_ivF(x)
        r=D._lift(cx) if r is None else r*D+cx
    return r
def rat_jet(R,D):
    m,N,Dn=R; v=pol_jet(N,D)/pol_jet(Dn,D)
    for _ in range(m): v=v*D
    return v
def rat_fl(R,d):
    m,N,Dn=R; return d**m*N.fl(d)/Dn.fl(d)

S0=iv.sqrt(iv.const(A_F)); LOG2=iv.log(IV(2.0))

def Phi2s(h,k,s,omr):
    """Jet of Phi2(h,k;r), r=s(1-omr), s=+-1; range from iv.Phi2 (monotone), derivatives as in jet.Phi2."""
    nv,K=h.nv,min(h.K,k.K,omr.K)
    r=(1.0-omr)*float(s)
    P0=iv.Phi2(h.c[0],k.c[0],r.c[0])
    h1,k1,o1=h.trunc(K-1),k.trunc(K-1),omr.trunc(K-1)
    omr2=o1*(2.0-o1); sq=omr2.sqrt()
    Fh=h1.phi()*(((k1-float(s)*h1)+float(s)*o1*h1)/sq).Phi()
    Fk=k1.phi()*(((h1-float(s)*k1)+float(s)*o1*k1)/sq).Phi()
    Qf=(h1-float(s)*k1).sqr()+2.0*float(s)*o1*h1*k1
    Fr=(Qf*(-0.5)/omr2).exp()*iv.INV_2PI/sq
    dr=[-float(s)*omr.partial(i) for i in range(nv)]
    D=[Fh*h.partial(i)+Fk*k.partial(i)+Fr*dr[i] for i in range(nv)]
    return Jet.integrate(P0,D,nv,K)
def Phi2s_grad(h,k,s,omr):
    omr2=omr*(2.0-omr); sq=omr2.sqrt()
    return h.phi()*(((k-float(s)*h)+float(s)*omr*h)/sq).Phi(), k.phi()*(((h-float(s)*k)+float(s)*omr*k)/sq).Phi()

def pair_upper_d(D,E,zeta,mu):
    """Upper bound jet for Psi at q=1-D (same formula as model.pair_upper)."""
    L=lambda x: x if isinstance(x,Jet) else D._lift(x)
    E=L(E); zeta=[L(z) for z in zeta]; mu=[L(m) for m in mu]
    w=[1.0-D*0.5, D*0.5]
    Ct=[[rat_jet(CT[i][j],D) for j in range(4)] for i in range(4)]
    Ctz=[sum((Ct[i][j]*zeta[j] for j in range(1,4)),Ct[i][0]*zeta[0]) for i in range(4)]
    tt=[rat_jet(MT[i],D)*E+Ctz[i] for i in range(4)]        # t_i / w_{blk(i)}
    Cz=[w[BLK[i]]*Ctz[i] for i in range(4)]                  # (C zeta)_i
    G=rat_jet(GCONST,D)*E.sqr()-0.5*sum((zeta[i]*Cz[i] for i in range(1,4)),zeta[0]*Cz[0])
    omr=rat_jet(OMR,D); omr2=omr*(2.0-omr)
    gb=[None]*4
    for a in range(2):
        s=SGN[a]
        hh=tt[a]/S0+mu[2*a]; kk=tt[2+a]/S0+mu[2*a+1]
        P2=Phi2s(hh,kk,s,omr)
        mh,mk=mu[2*a],mu[2*a+1]
        quad=((mh-float(s)*mk).sqr()+2.0*float(s)*omr*mh*mk)/(2.0*omr2)
        G=G+w[a]*(quad+P2.log())
        Fh,Fk=Phi2s_grad(hh,kk,s,omr)
        gb[a]=Fh/P2/S0; gb[2+a]=Fk/P2/S0
    res=[gb[i]-zeta[i] for i in range(4)]
    Cr=[w[BLK[i]]*sum((Ct[i][j]*res[j] for j in range(1,4)),Ct[i][0]*res[0]) for i in range(4)]
    corr=0.5*sum((res[i]*Cr[i] for i in range(1,4)),res[0]*Cr[0])
    H=-(w[0]*w[0].log()+w[1]*w[1].log())
    return G+corr+H+LOG2

def C_float(d):
    w=[1-d/2,d/2]
    Ct=np.array([[rat_fl(CT[i][j],d) for j in range(4)] for i in range(4)])
    return Ct*np.array([w[BLK[i]] for i in range(4)])[:,None], np.array([rat_fl(MT[i],d)*w[BLK[i]] for i in range(4)])

if __name__=="__main__":
    E_LO=float(sys.argv[1]); E_HI=float(sys.argv[2]); NS=int(sys.argv[3]); QA=float(sys.argv[4])
    GEOM=len(sys.argv)>6 and sys.argv[6]=="geom"
    QREL=float(os.environ.get('QREL','40')); VERB=os.environ.get("VERB")=="1"; MAXIT=int(os.environ.get('MAXIT','60'))
    t00=time.time()
    def log(*a): print(*a,flush=True)
    log(f"# cert_low c=0.9 p=4 b=0: e in [{E_LO!r},{E_HI!r}] {NS} strips{' (geometric)' if GEOM else ''}, q from {QA}, variable d=1-q, QREL={QREL}")
    # reuse the floating-point helpers of cert_far.py (trial points only; not part of the rigorous evaluation)
    from scipy.special import ndtr
    SQ=np.sqrt(1.1)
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
    def Hbin(d):
        Dd=IV(d); return -(Dd*iv.log(Dd)+(1.0-Dd)*iv.log(1.0-Dd))
    class AccPair(pair.PairProblem):
        """pair.py problem with the conditional covariance C and mean m_c taken from the exact rational forms (float)."""
        def __init__(self,q,e):
            super().__init__(min(q,0.99),e,c,p)          # fills w, r, Rinv etc. at a safe q, then overwritten
            self.q=q; xi1=c+(1-c)*p/2; xq1=c*q+(1-c)*p*q**(p-1)/2
            self.w=np.array([(1+q)/2,(1-q)/2]); self.r=self.sg*xq1/xi1
            self.Rinv=[np.linalg.inv(np.array([[1,rr],[rr,1]])) for rr in self.r]
            Cf,mt=C_float(1.0-q); self.mean=mt*e; self.Lc=np.linalg.cholesky(Cf)
            self.const=-e*e/(0.5+(c*q**2+(1-c)*q**p)/2)
    def Psi_acc(q,e,v0):
        pr=AccPair(q,e); v,Gv,it,nrm=pair.solve(pr,v0); return v,nrm,pr
    def trial(q,e,v0,fallback=None):
        """float saddle (Newton of pair.py on the cancellation-free C); zeta = Lc^{-T} z.  Any trial is valid.
        If Newton fails (q extremely close to 1) the nearest path trial (zeta,mu) is used unchanged."""
        try:
            v,nrm,pr=Psi_acc(q,e,v0)
            if not np.all(np.isfinite(v)): raise ValueError
            return np.linalg.solve(pr.Lc.T,v[:4]),v[4:],v,nrm
        except Exception:
            if fallback is None: raise
            return fallback[0],fallback[1],None,np.nan
    def evalboxes(B,TR):
        """B: (n,4) d_lo,d_hi,e_lo,e_hi.  Rigorous lower bound of M=2 LBSigma-UB over each box."""
        dc=0.5*(B[:,0]+B[:,1]); ec=0.5*(B[:,2]+B[:,3])
        zeta=[IV(TR[:,i]) for i in range(4)]; mu=[IV(TR[:,4+i]) for i in range(4)]; t1=TR[:,8]
        out=[]
        for (dl,dh,el,eh) in ((dc,dc,ec,ec),(B[:,0],B[:,1],B[:,2],B[:,3])):
            Dj=Jet.var(0,IV(dl,dh),2,2); Ej=Jet.var(1,IV(el,eh),2,2)
            out.append(2.0*model.sigma_lower(Ej,t1)-pair_upper_d(Dj,Ej,zeta,mu))
        Mc,Mb=out
        dd=(IV(B[:,0])-IV(dc)).hull(IV(B[:,1])-IV(dc)); de=(IV(B[:,2])-IV(ec)).hull(IV(B[:,3])-IV(ec))
        lb=Mc.c[0]+Mc.c[1]*dd+Mc.c[2]*de+Mb.c[3]*dd.sqr()+Mb.c[4]*dd*de+Mb.c[5]*de.sqr()
        aq=(Mc.c[1].abs()*dd.abs()).hi+np.maximum(0,-(Mb.c[3]*dd.sqr()).lo)+0.5*(Mb.c[4]*dd*de).abs().hi
        ae=(Mc.c[2].abs()*de.abs()).hi+np.maximum(0,-(Mb.c[5]*de.sqr()).lo)+0.5*(Mb.c[4]*dd*de).abs().hi
        return lb.lo,aq,ae
    if GEOM:   # E_LO + (E_HI-E_LO)*2^{-k}: finer strips where Sigma is small
        es=[E_LO]+[E_LO+(E_HI-E_LO)*2.0**(-k) for k in range(NS-1,-1,-1)]
        es[-1]=E_HI; es=np.array(es)
    else: es=np.linspace(E_LO,E_HI,NS+1)
    tot=0; worst=np.inf
    for s in range(len(es)-1):
        el,eh=float(es[s]),float(es[s+1]); ecs=0.5*(el+eh); ts=time.time()
        tau1=tau_of_e(ecs)
        Ec=Jet.var(0,IV(ecs),1,2); Eb=Jet.var(0,IV(el,eh),1,2)
        Lc=model.sigma_lower(Ec,np.array(tau1)); Lb=model.sigma_lower(Eb,np.array(tau1))
        dE=(IV(el)-IV(ecs)).hull(IV(eh)-IV(ecs))
        Smin=float((Lc.c[0]+Lc.c[1]*dE+Lb.c[2]*dE.sqr()).lo)
        if not Smin>0: log(f"strip {s} [{el!r},{eh!r}]: Sigma lower bound {Smin:.3e} <= 0, STOP"); break
        lo,hi=1e-15,0.5
        for _ in range(100):
            m=0.5*(lo+hi)
            if Hbin(m).hi<Smin: lo=m
            else: hi=m
        delta=lo; assert Hbin(delta).hi<Smin
        d1=float(iv.dn(2*delta))        # q>=1-d1  =>  (1-q)/2 <= d1/2 <= delta  =>  Psi <= Sigma+H(delta) < 2 Sigma
        dmax=1.0-QA
        # floating saddles along the strip centre (continuation in q)
        P0,v,_=pair.Psi(0.0,ecs,c,p,v0=psi0_start(ecs)); qq=0.0; path=[(0.0,v.copy())]; zm=[None]; nfb=0
        while qq<1-d1:
            st=min(0.0025,max((1-qq)/8,1e-9)); qn=min(qq+st,1-d1)
            try: z_,m_,v_,_=trial(qn,ecs,v)
            except Exception: break
            qq=qn; v=v_; path.append((qq,v.copy())); zm.append((z_,m_))
        pq=np.array([x for x,_ in path])
        edges=[d1]; x=d1
        while x<dmax: x=min(dmax,x+min(0.01,x/QREL)); edges.append(x)
        todo=[(edges[i],edges[i+1],el,eh) for i in range(len(edges)-1)]
        nb=0; it=0; smin_lb=np.inf
        while todo:
            it+=1; B=np.array(todo); TR=np.zeros((len(todo),9))
            for i,(dl,dh,a,b) in enumerate(todo):
                qc=1-0.5*(dl+dh); ec=0.5*(a+b); j=int(np.argmin(np.abs(pq-qc)))
                z,m,_,nrm=trial(qc,ec,path[j][1],zm[j] if j>0 else None)
                if not np.isfinite(nrm): nfb+=1
                TR[i,:4]=z; TR[i,4:8]=m; TR[i,8]=tau1 if ec==ecs else tau_of_e(ec)
            with np.errstate(all='ignore'):
                lb,AQ,AE=evalboxes(B,TR)
            nxt=[]
            for i,(dl,dh,a,b) in enumerate(todo):
                if lb[i]>0: nb+=1; smin_lb=min(smin_lb,lb[i]); continue
                if dh-dl<1e-12*max(dl,1e-300) or it>=MAXIT:
                    log(f"FAIL d=[{dl!r},{dh!r}] e=[{a!r},{b!r}] lb={lb[i]:.3e}"); raise SystemExit(1)
                if not (AE[i]>AQ[i]): m=0.5*(dl+dh); nxt+=[(dl,m,a,b),(m,dh,a,b)]
                else: m=0.5*(a+b); nxt+=[(dl,dh,a,m),(dl,dh,m,b)]
            todo=nxt
            if VERB: log(f"   it {it}: {len(todo)} left, certified {nb}")
        tot+=nb; worst=min(worst,smin_lb)
        log(f"strip {s} e=[{el!r},{eh!r}] Smin={Smin:.5e} d1={d1:.6e} (q1={1-d1:.10f}) boxes={nb} fallback_trials={nfb} path_qmax={pq[-1]:.10f} min_lb={smin_lb:.3e} ({time.time()-ts:.0f}s, total {time.time()-t00:.0f}s)")
    else:
        log(f"# DONE {len(es)-1} strips, {tot} boxes, smallest certified lower bound {worst:.3e}, {time.time()-t00:.0f}s")
