# Pointwise interval certificate of  Psi_Omega(q;e) <= Psi^l(q) + eps < 2 Sigma(e)   (REPORT2.md sec.3).
# Float code (joint.py) only supplies TRIAL points (a, tilt, t0, mu0, y2, m, lam); every inequality is checked in ia.py.
#  Psi^l = log2 + H(w) + sup_t inf_mu G <= log2 + H(w) + G(t0,mu0) + 1/2 grad_t^T Ptt^{-1} grad_t - c0
#   (G(.,mu0) = quadratic with Hessian -Ptt (Ptt>0 certified) + concave sum of log Phi2  =>  strong-concavity bound).
#  eps: sup_{rho in [0,RMAX], k real} l - phi  bounded with the polynomial minorant f(u) >= sum_{j=3}^{8} (-1)^{j+1} u^j/(2j).
#  2 Sigma >= 2[log2 + min_lam L(lam; m0) - y2^2/c - yp^2/(1-c)], min_lam by a certified bracket (L convex).
import os,sys,time
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import ia
from ia import I
import joint
from joint import pair, core, trunc
RMAX=F(9,2)     # rho=m/k <= L+2+eta, eta<=1/4
def Fr(x): return F(str(float(x))) if isinstance(x, float) else F(x)  # exact shortest decimal (c=0.9 -> 9/10), review rv_cert_code_mb
def mat(n,m): return [[I(0) for _ in range(m)] for _ in range(n)]
def mm(A,B):
    n=len(A); m=len(B[0]); kk=len(B); C=mat(n,m)
    for i in range(n):
        for j in range(m):
            s=I(0)
            for l in range(kk): s=s+A[i][l]*B[l][j]
            C[i][j]=s
    return C
def tr(A): return [list(r) for r in zip(*A)]
def mv(A,x): return [sum((A[i][j]*x[j] for j in range(len(x))),I(0)) for i in range(len(A))]
def dot(x,y): return sum((x[i]*y[i] for i in range(len(x))),I(0))
def inv(A):
    n=len(A); M=[list(A[i])+[I(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        piv=M[c][c]; assert piv.lo>0 or piv.hi<0, "pivot"
        pinv=piv.inv(); M[c]=[x*pinv for x in M[c]]
        for r in range(n):
            if r!=c:
                fct=M[r][c]; M[r]=[M[r][j]-fct*M[c][j] for j in range(2*n)]
    return [row[n:] for row in M]
def posdef(A):   # interval Cholesky pivots > 0  =>  every matrix in the box is positive definite
    n=len(A); Lm=mat(n,n)
    for j in range(n):
        s=A[j][j]-sum((Lm[j][k].sq() for k in range(j)),I(0))
        if not s.lo>0: return False
        Lm[j][j]=ia.sqrt(s)
        for i in range(j+1,n):
            Lm[i][j]=(A[i][j]-sum((Lm[i][k]*Lm[j][k] for k in range(j)),I(0)))/Lm[j][j]
    return True
def Kblock(q,k,ck):
    f1=lambda x: ck*k*x**(k-1)/2; f2=lambda x: ck*k*(k-1)*x**(k-2)/2
    w=[(1+q)/2,(1-q)/2]; sg=[1,-1]; K=[[F(0)]*4 for _ in range(4)]
    for a in range(2):
        for b in range(2):
            hh=(w[a] if a==b else 0)*f1(F(1))+w[a]*w[b]*f2(F(1))
            hp=(sg[a]*w[a]*f1(q) if a==b else 0)+sg[a]*sg[b]*w[a]*w[b]*f2(q)
            K[a][b]=hh; K[2+a][2+b]=hh; K[a][2+b]=hp; K[2+b][a]=hp
    return K
def Lmat(p):
    L=[[F(0)]*8 for _ in range(6)]
    for j in range(4): L[j][j]=F(1); L[j][4+j]=F(1)
    L[4][0]=L[4][1]=F(1,2); L[4][4]=L[4][5]=F(1,p); L[5][2]=L[5][3]=F(1,2); L[5][6]=L[5][7]=F(1,p)
    return L
def Psi_up(q,e,c,p,a,beta,gam,tau,c0t,t0,mu0):
    q=Fr(q); e=Fr(e); c=Fr(c); a=[Fr(x) for x in a]; beta=Fr(beta); gam=Fr(gam); tau=Fr(tau); c0t=Fr(c0t)
    t0=[I(Fr(x)) for x in t0]; mu0=[Fr(x) for x in mu0]
    w=[(1+q)/2,(1-q)/2]; sg=[1,-1]; ss=[1,-1]
    Kt=[[F(0)]*8 for _ in range(8)]
    K2=Kblock(q,2,c); Kp=Kblock(q,p,1-c)
    for i in range(4):
        for j in range(4): Kt[i][j]=K2[i][j]; Kt[4+i][4+j]=Kp[i][j]
    Kt=[[I(x) for x in r] for r in Kt]; L=[[I(x) for x in r] for r in Lmat(p)]
    G=mm(mm(L,Kt),tr(L)); Gi=inv(G)
    sc=ia.sqrt(c); sw=[ia.sqrt(x) for x in w]
    th=[I(0)]*4
    for r1 in range(2):
        for r2 in range(2):
            co=-(a[r1]*a[r2])/(2*sc*sw[r1]*sw[r2])
            th[r1]=th[r1]+co; th[2+r1]=th[2+r1]+co*(ss[r2]*sg[r1])
    k0=I(2*(a[0]**2+a[1]**2)); tt=th+[I(0)]*4
    Ktt=mv(Kt,tt); cx=mv(L,Ktt); hv=mv(Gi,cx); s2=dot(tt,Ktt)-dot(cx,hv)
    assert s2.lo>0
    A_=1/(2*s2)-tau; assert A_.lo>0, "tau too large"
    c2=1/(4*A_*s2*s2)-1/(2*s2); c1=-gam/(2*A_*s2); cc0=I(gam*gam)/(4*A_)
    Pm=[[Gi[i][j]-2*c2*hv[i]*hv[j] for j in range(6)] for i in range(6)]
    bv=[(2*c2*k0+c1)*hv[i] for i in range(6)]; cc=c2*k0*k0+c1*k0+cc0
    x0=t0+[I(e),I(e)]
    Px=mv(Pm,x0)
    macro=-dot(x0,Px)/2+dot(bv,x0)+cc
    grad=[-Px[i]+bv[i] for i in range(4)]
    Ptt=[r[:4] for r in Pm[:4]]
    assert posdef(Ptt), "Ptt not certified PD"
    Pinv=inv(Ptt)
    xi1=c+(1-c)*F(p,2); xq1=c*q+(1-c)*p*q**(p-1)/2
    al=sum((a[r]/(2*sw[r]) for r in range(2)),I(0))
    blk=I(0); bconst=I(0)
    for b in range(2):
        be=sum((a[r]*(ss[r]*sg[b])/(2*sw[r]) for r in range(2)),I(0))
        l2=[al/sc,be/sc]
        C2=[[I(c),I(sg[b]*c*q)],[I(sg[b]*c*q),I(c)]]
        cv=mv(C2,l2); sx=dot(l2,cv)
        Cy=[[I(xi1),I(sg[b]*xq1)],[I(sg[b]*xq1),I(xi1)]]
        den=1+2*beta*sx
        Cyb=[[Cy[i][j]-2*beta*cv[i]*cv[j]/den for j in range(2)] for i in range(2)]
        sv=[ia.sqrt(Cyb[0][0]),ia.sqrt(Cyb[1][1])]; rr=Cyb[0][1]/(sv[0]*sv[1])
        bconst=bconst+w[b]*(-ia.log(den)/2)
        idx=[b,2+b]
        ups=[t0[idx[j]]/w[b]/sv[j] for j in range(2)]
        h=ups[0]+mu0[2*b]; k=ups[1]+mu0[2*b+1]
        P2=ia.Phi2(h,k,rr); dh,dk=ia.dPhi2(h,k,rr)
        lp=ia.log(P2); gh=dh/P2; gk=dk/P2
        om=1-rr.sq(); m1=I(mu0[2*b]); m2=I(mu0[2*b+1])
        quad=(m1.sq()-2*rr*m1*m2+m2.sq())/(2*om)
        blk=blk+w[b]*(quad+lp)
        grad[idx[0]]=grad[idx[0]]+gh/sv[0]; grad[idx[1]]=grad[idx[1]]+gk/sv[1]
    corr=dot(grad,mv(Pinv,grad))/2
    H=-(w[0]*ia.log(I(w[0]))+w[1]*ia.log(I(w[1])))
    val=ia.ln2()+H+macro+blk+bconst+corr-c0t
    return val,corr
def flow_poly(u):   # f(u) >= sum_{j=3}^{8} (-1)^{j+1} u^j/(2j),  valid 0<=u<=1
    return sum((F((-1)**(j+1),2*j)*u**j for j in range(3,9)),F(0))
KMAX=F(9,2)     # k_a = a^T(L-B)a <= (L+2+eta)|a|^2, |a|=1
def eps_cert(phis,gp,rho,k,tau):
    """sup over D={0<=k<=KMAX, 0<=rho<=RMAX} of l(k,rho k) - phi, phi >= flow_poly(clip(rho-1,0,1)).
    l = phis + gp k d/k* - tau (k-k*)^2, d = rho-rho*.  Q(d) := max_{0<=k<=KMAX}[gp k d/k* - tau(k-k*)^2] is
    nondecreasing in d (k>=0), so on a d-box Q <= Q(d_hi)."""
    phis,gp,rho,k,tau=map(Fr,(phis,gp,rho,k,tau))
    def Q(d):
        ko=k+gp*d/(2*tau*k); kc=min(max(ko,F(0)),KMAX); return gp*kc*d/k-tau*(kc-k)**2
    e1=phis+Q(1-rho)                              # rho in [0,1]: phi>=0
    e3=phis+Q(RMAX-rho)-flow_poly(F(1))           # rho in [2,RMAX]: phi=f(1)
    best=F(-10**9); stack=[(F(0),F(1))]; out=F(-10**9)
    while stack:                                  # rho in [1,2], u=rho-1
        lo,hi=stack.pop()
        flo=sum((I(F((-1)**(j+1),2*j))*(I(lo,hi)**j) for j in range(3,9)),I(0)).lo
        ub=phis+Q(hi+1-rho)-flo
        mid=(lo+hi)/2; best=max(best,phis+Q(mid+1-rho)-flow_poly(mid))
        if ub<=best+F(1,10**11) or hi-lo<F(1,2**22):
            out=max(out,ub); continue
        stack+=[(lo,mid),(mid,hi)]
    return max(e1,e3,out)
def Sigma_low(e,c,p):
    y2,_=core.opt_y2(e,c,p); yp=e-y2
    xi1=c+(1-c)*p/2; u=(2*y2+p*yp)/np.sqrt(xi1)
    _,l,m=core.J_full(u)
    e_,c_,y2_=Fr(e),Fr(c),Fr(y2); yp_=e_-y2_; m_=Fr(m)
    U=(2*y2_+p*yp_)/ia.sqrt(c_+(1-c_)*F(p,2))
    def Ld(lam):
        lam=F(lam); x=lam+U-m_; Ph=ia.Phi(x); return I(lam*lam/2-lam*m_)+ia.log(Ph), (lam-m_)+ia.phi(x)/Ph
    dl=F(1,10**9); la=Fr(l)-dl; lb=Fr(l)+dl
    La,da=Ld(la); Lb,db=Ld(lb)
    assert da.hi<0 and db.lo>0, "bracket"
    Jlow=La.lo+da.lo*(lb-la)
    return 2*(ia.ln2().lo+Jlow-y2_**2/c_-yp_**2/(1-c_))
def cert_point(q,e,c,p,v0=None):
    r=joint.bound(q,e,c,p,v0=v0)
    use_dual = r['up']<r['Psi'] and r['eps']<=1e-3*abs(r['up']-r['Psi'])
    if use_dual:
        P,v,B,WW,n,a,k,m=joint.plugin(q,e,c,p,v0)
        rho=m/k; u=rho-1; phis=float(joint.f(u)); gp=float(joint.fp(u)); tau=r['tau']
        beta=gp/k; gl=-gp*rho/k; gam=gl+2*tau*k; c0=phis-beta*m-gl*k-tau*k*k
        _,vl,nrm,pr=joint.Psi_tilt(q,e,c,p,a,beta,gam,tau,r['v'].copy())
        t0=pr.t_of(vl[:4]); mu0=vl[4:]
        val,corr=Psi_up(q,e,c,p,a,beta,gam,tau,c0,t0,mu0)
        eps=eps_cert(phis,gp,rho,k,tau)
    else:
        pr=pair.PairProblem(q,e,c,p); v=r['v']; t0=pr.t_of(v[:4]); mu0=v[4:]
        val,corr=Psi_up(q,e,c,p,[1.0,0.0],0,0,0,0,t0,mu0); eps=F(0)
    return r,use_dual,val,corr,eps
if __name__=="__main__":
    c=float(sys.argv[1]); p=int(sys.argv[2]); qmax=float(sys.argv[3]); dq=float(sys.argv[4])
    from scipy.optimize import brentq
    Et=brentq(lambda x: float(core.spectral(x,c,p)[2]),0.4,1.0,xtol=1e-13)
    es=[Et if float(x)<0 else float(x) for x in sys.argv[5:]]
    for e in es:
        t1=time.time(); S2=Sigma_low(e,c,p)
        print(f"# e={e:.9f} 2Sigma_low={float(S2):.15f} (float 2Sigma={2*pair.Sigma(e,c,p):.15f})",flush=True)
        n_ok=0; n_all=0; worst=None
        for sgn in (1,-1):
            v=None; q=0.0
            while True:
                q=round(q+sgn*dq,6)
                if abs(q)>qmax+1e-12: break
                r,ud,val,corr,eps=cert_point(q,e,c,p,v0=v); v=r['v']
                marg=val.hi+eps-S2; ok=marg<0; n_all+=1; n_ok+=ok
                if worst is None or marg>worst[0]: worst=(marg,q)
                print(f"q={q:+.4f} dual={int(ud)} Psi_up-2S_low={float(val.hi-S2):+.6e} eps={float(eps):+.2e} margin={float(marg):+.6e} float(up-2S)={min(r['up'],r['Psi'])-2*pair.Sigma(e,c,p):+.6e} corr={float(corr.hi):.1e} width={float(val.width()):.1e} {'OK' if ok else 'FAIL'}",flush=True)
        print(f"CERT e={e:.9f} certified {n_ok}/{n_all} grid points, worst margin {float(worst[0]):+.4e} at q={worst[1]}, time {time.time()-t1:.0f}s",flush=True)
