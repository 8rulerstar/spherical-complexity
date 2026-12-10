# Near-origin interval certificate, (c,p)=(0.9,3), b=0, WITHOUT truncation:  Psi(q;e) <= U(q;tau) and
#   U(q) = 2Sigma(e) + q^2 f(q),  f(q) = A2 + b3 q + ... + b8 q^6 + R q^7  (Taylor model in s=|q|, sign sg fixed).
# U = certify-even PROOF.md sec.4 upper bound along the path zeta0+q zeta1+q^2 zeta2, mu0+q mu1+q^2 mu2
#   (zeta0,mu0,zeta1,mu1 exact (model.path_coeffs, valid for p=3: checked by t_path.py); zeta2,mu2 fitted vectors).
# a0=2Sigma and a1=0 are analytic (path point exact saddle at q=0, rho(0)=0, Psi'(0)=0); A2=min(computed a2, kappa_lo D(tau_hi)/2).
# Output per tau-box and sign: the certified prefix (0, qA] of [0,QN] on which f<0.
# usage: python cn3.py TAU_LO TW QN  > ../../logs/cont_near_p3.log
import os,sys,time
HERE='<evidence>/odd-p-trunc/calc/cont'; sys.path.insert(0,HERE)
import numpy as np, m3, iv, pair
from m3 import model
from iv import IV
from tm import TM
from jet import Jet
NORD=8; c,p=0.9,3
TAU_LO=float(sys.argv[1]); TW=float(sys.argv[2]); QN=float(sys.argv[3]); NC=int(os.environ.get('NC','600'))
t00=time.time()
def log(*a): print(*a,flush=True)
log(f"# cn3: c=0.9 p=3 b=0, TM order {NORD}, QN={QN}, tau from {TAU_LO}, tau width {TW}, {NC} q-cells")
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
qt_lo=model.tau_quantities(IV(np.array([TT_LO]))); qt_hi=model.tau_quantities(IV(np.array([TT_HI])))
log(f"# tau_t in [{TT_LO!r},{TT_HI!r}]  D(lo)<={qt_lo['D'].hi[0]:.3e}  D(hi)>={qt_hi['D'].lo[0]:.3e}")
log(f"# E_t in [{qt_lo['e'].lo[0]!r},{qt_hi['e'].hi[0]!r}]")
ql=model.tau_quantities(IV(np.array([TAU_LO])))
log(f"# e(TAU_LO) in [{ql['e'].lo[0]!r},{ql['e'].hi[0]!r}]")
def D_jet(T):
    t=Jet.var(0,T,1,1); m=t.phi()/t.Phi(); u=t+m
    C,A,S0,P=model.C,model.A,model.S0,model.P
    y2=(S0*u-(m*(float(P*(P-2))*(1.0-C)))/(2.0*S0))/(2.0+float(P)*(1.0-C)/C)
    ybar=2.0*y2/iv.sqrt(C); Vy=1.0-(C/A)*(m*u)
    return ybar+Vy-2.0, ybar
edges=np.append(np.arange(TAU_LO,TT_HI,1e-4),TT_HI)
Dj,yb=D_jet(IV(edges[:-1],edges[1:]))
log(f"# D'(tau) min over [{TAU_LO},{TT_HI}]: {Dj.c[1].lo.min():.4e}   min ybar: {yb.c[0].lo.min():.4f}")
assert Dj.c[1].lo.min()>0 and yb.c[0].lo.min()>-1
def zm2(t):
    d=model.tau_quantities(IV(np.array([t]))); e=float(d['e'].mid()[0])
    h=0.01; P0,v0,_=pair.Psi(0.0,e,c,p); out=[]
    for q in (h,-h):
        P,v,_=pair.Psi(q,e,c,p,v0=v0); pr=pair.PairProblem(q,e,c,p); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
    pr=pair.PairProblem(0,e,c,p); z0=np.linalg.solve(pr.Lc.T,v0[:4])
    return np.concatenate([(out[0][0]+out[1][0]-2*z0)/(2*h*h),(out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)])
tg=np.linspace(TAU_LO,TT_HI,21); Z2=np.array([zm2(t) for t in tg])
log(f"# path zeta2,mu2 fitted at 21 tau points ({time.time()-t00:.0f}s)")
XS=np.linspace(0,QN,NC+1)
def check(T,last,sg):
    n=len(T.lo); tc=T.mid()
    d,z0,z1,m0,m1,D1=model.path_coeffs(T)
    Z=[np.interp(tc,tg,Z2[:,i]) for i in range(8)]
    s=TM.var(NORD,QN,(n,)); q=s*float(sg)
    zeta=[q*z1[i]+z0[i]+q.sqr()*IV(Z[i]) for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*IV(Z[4+i]) for i in range(4)]
    U=model.pair_upper(q,d['e'],zeta,mu)
    assert np.all((U.a[1].lo<=0)&(U.a[1].hi>=0)) and np.all((U.a[0].lo<=(d['Sig']*2.0).hi)&(U.a[0].hi>=(d['Sig']*2.0).lo)), 'a0/a1'; print('# a0/a1 ok sign',sg,flush=True)
    a2c=U.a[2].hi
    Db=model.tau_quantities(IV(T.hi))['D'].hi
    a2a=np.where(last,0.0,np.where(Db<=0,iv.up(d['kappa'].lo*Db*0.5),np.inf))
    A2=np.minimum(a2c,a2a)
    ok=np.ones(n,bool); qA=np.zeros(n); worst=np.full(n,-np.inf)
    for i in range(1,NC+1):
        X=IV(XS[i-1],XS[i])
        r=U.R
        for k in range(NORD,2,-1): r=r*X+U.a[k]
        v=iv.up(A2+(r*X).hi)          # f <= A2 + X*(b3+...)
        good=ok&((v<0)|((A2<=0)&(r.hi<0)))   # second form: x>0, A2<=0, b3+b4x+...<0 on X  =>  f<0 strictly
        qA=np.where(good,XS[i],qA); worst=np.where(good,np.maximum(worst,v/np.maximum(XS[i-1],XS[1])**0),worst)
        ok=good
    return qA,U,A2,d
ed=[TAU_LO+i*TW for i in range(int((TT_HI-TAU_LO)/TW)+1)]
ed=[x for x in ed if x<TT_HI]+[TT_HI]
T=IV(np.array(ed[:-1]),np.array(ed[1:])); last=np.array([b>=TT_HI for b in ed[1:]])
res={}
for sg in (-1,1):
    qA,U,A2,d=check(T,last,sg); res[sg]=qA
    log(f"## sign {sg:+d}: min certified prefix qA over tau-boxes = {qA.min():.5f}; a1 encl max|.|={np.max(np.maximum(abs(U.a[1].lo),abs(U.a[1].hi))):.2e}; a3 range [{U.a[3].lo.min():+.5f},{U.a[3].hi.max():+.5f}]; |R|max={np.max(np.maximum(abs(U.R.lo),abs(U.R.hi))):.2e} ({time.time()-t00:.0f}s)")
for i in range(len(ed)-1):
    if i%max(1,(len(ed)-1)//60)==0 or i==len(ed)-2:
        dd=model.tau_quantities(IV(np.array([ed[i]]),np.array([ed[i+1]])))
        log(f"tau=[{ed[i]:.7f},{ed[i+1]:.7f}] e=[{dd['e'].lo[0]:.8f},{dd['e'].hi[0]:.8f}] D_hi={dd['D'].hi[0]:+.3e} qA(-)={res[-1][i]:.5f} qA(+)={res[1][i]:.5f}")
np.save(os.path.join(HERE,os.environ.get('OUT','cn3_qA')+'.npy'),np.array([ed[:-1],ed[1:],res[-1],res[1]]))
log(f"# RESULT tau-boxes {len(ed)-1} cover [{TAU_LO!r},{TT_HI!r}]; q<0: certified on [-qA,0) with min qA={res[-1].min():.5f}; q>0: (0,qA(+)] per box, min {res[1].min():.5f}  ({time.time()-t00:.0f}s)")
