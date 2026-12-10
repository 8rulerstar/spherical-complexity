# Copy of ../../certify-even/calc/model.py with the mixing weight c as a VARIABLE (interval, or jet coordinate).
# [explicit-c2] P is a module global (default 4); callers set modelc.P=p before set_c. General p since explicit-c2.
# p=4, b=0.  Changes against model.py:
#   * c is set by set_c(Cobj) (IV or Jet); A=xi'(1)=2-c, BB=xi''(1)=6-5c, S0=sqrt(A) are written with a single c.
#   * no decimal literal: callers pass c as dyadic floats (exact).
#   * tau_quantities: y_p^2/(1-c) is written (1-c)*k^2 with k=y_p/(1-c) (no division by 1-c, finite at c=1).
#   * sigma_lower_chord: lower bound for Sigma(e) without 1/(1-c) (chord of the concave J), valid as c->1.
# Formulas: ../../certify-even/PROOF.md sec.3-4 (pair_upper, path_coeffs unchanged).
import numpy as np, iv
from iv import IV
from jet import Jet
P=4; B0=0.0
LOG2=iv.log(IV(2.0))
SG=[1.0,-1.0]
C=A=BB=S0=None
def set_c(Cobj):
    """Cobj: IV (array) or Jet.  A=c+(1-c)p/2 = 2-c, BB=c+(1-c)p(p-1)/2 = 6-5c for p=4."""
    global C,A,BB,S0
    C=Cobj
    if P==4: A=2.0-Cobj; BB=6.0-5.0*Cobj           # p=4: identical to explicit-c (bitwise)
    else:                                           # [explicit-c2] general p: A=p/2-(p/2-1)c, BB=p(p-1)/2-(p(p-1)/2-1)c
        A=0.5*P-(0.5*P-1.0)*Cobj; BB=0.5*P*(P-1)-(0.5*P*(P-1)-1.0)*Cobj
    S0=A.sqrt() if isinstance(A,Jet) else iv.sqrt(A)

def _pw(Q,n):
    r=Q
    for _ in range(n-1): r=r*Q
    return r
def xis(Q):
    q2=Q.sqr()
    if P==4:
        xi=q2*(q2+C*(1.0-q2))*0.5                  # (c q^2+(1-c)q^4)/2
        xi1=Q*(2.0*q2+C*(1.0-2.0*q2))              # c q+(1-c) 2 q^3
    else:                                          # [explicit-c2] general p
        qp2=_pw(Q,P-2)
        xi=q2*(qp2+C*(1.0-qp2))*0.5                # (c q^2+(1-c)q^p)/2
        xi1=Q*((0.5*P)*qp2+C*(1.0-(0.5*P)*qp2))    # c q+(1-c)(p/2) q^(p-1)
    return xi,xi1
def comp(Q,k,ck):
    Ak=ck*(k/2.0); Bk=ck*(k*(k-1)/2.0)
    ak=_pw(Q,k-1)*ck*(k/2.0)
    bk=(_pw(Q,k-2) if k>2 else Q._lift(IV(1.0)))*ck*(k*(k-1)/2.0)
    return Ak,Bk,ak,bk
def gamma(Q):
    w=[(1.0+Q)*0.5,(1.0-Q)*0.5]
    Gtt=[[None]*4 for _ in range(4)]; gE=[None]*4; gEp=[None]*4
    for k,ck in ((2,C),(P,1.0-C)):
        Ak,Bk,ak,bk=comp(Q,k,ck)
        K=[[None]*4 for _ in range(4)]
        for a in range(2):
            for b in range(2):
                hh=w[a]*w[b]*Bk+(w[a]*Ak if a==b else 0.0)
                hp=w[a]*w[b]*bk*(SG[a]*SG[b])+(w[a]*ak*SG[a] if a==b else 0.0)
                K[a][b]=hh; K[2+a][2+b]=hh; K[a][2+b]=hp; K[2+b][a]=hp
        for i in range(4):
            for j in range(4):
                Gtt[i][j]=K[i][j] if Gtt[i][j] is None else Gtt[i][j]+K[i][j]
            e1=(K[i][0]+K[i][1])*(1.0/k); e2=(K[i][2]+K[i][3])*(1.0/k)
            gE[i]=e1 if gE[i] is None else gE[i]+e1
            gEp[i]=e2 if gEp[i] is None else gEp[i]+e2
    return w,Gtt,gE,gEp

def entropy(w): return -(w[0]*w[0].log()+w[1]*w[1].log())

def pair_upper(Q,E,zeta,mu,want_parts=False):
    """Same as model.pair_upper (CE PROOF sec.4)."""
    L=lambda x: x if isinstance(x,type(Q)) else Q._lift(x)
    E=L(E); zeta=[L(z) for z in zeta]; mu=[L(m) for m in mu]
    w,Gtt,gE,gEp=gamma(Q)
    xi,xi1=xis(Q)
    det=0.25-xi.sqr()
    Cm=[[Gtt[i][j]-((gE[i]*gE[j]+gEp[i]*gEp[j])*0.5-xi*(gE[i]*gEp[j]+gEp[i]*gE[j]))/det for j in range(4)] for i in range(4)]
    s=0.5+xi
    mc=[(gE[i]+gEp[i])*E/s for i in range(4)]
    Cz=[sum((Cm[i][j]*zeta[j] for j in range(1,4)),Cm[i][0]*zeta[0]) for i in range(4)]
    t=[mc[i]+Cz[i] for i in range(4)]
    G=-(E.sqr()/s)-0.5*sum((zeta[i]*Cz[i] for i in range(1,4)),zeta[0]*Cz[0])
    gb=[None]*4
    for a in range(2):
        r=xi1*(SG[a]/1.0)/A
        hh=(t[a]/w[a]-B0)/S0+mu[2*a]; kk=(t[2+a]/w[a]-B0)/S0+mu[2*a+1]
        P2=type(Q).Phi2(hh,kk,r)
        quad=(mu[2*a].sqr()-2.0*r*mu[2*a]*mu[2*a+1]+mu[2*a+1].sqr())/(2.0*(1.0-r.sqr()))
        G=G+w[a]*(quad+P2.log())
        Fh,Fk=type(Q).Phi2_grad(hh,kk,r)
        gb[a]=Fh/P2/S0; gb[2+a]=Fk/P2/S0
    res=[gb[i]-zeta[i] for i in range(4)]
    Cr=[sum((Cm[i][j]*res[j] for j in range(1,4)),Cm[i][0]*res[0]) for i in range(4)]
    corr=0.5*sum((res[i]*Cr[i] for i in range(1,4)),res[0]*Cr[0])
    U=G+corr+entropy(w)+LOG2
    if want_parts: return U,dict(G=G,corr=corr,t=t,res=res)
    return U

def mills_iv(T):
    """s(tau)=phi/Phi on an interval tau (s decreasing)."""
    a=iv.phi(IV(T.hi))/iv.Phi(IV(T.hi)); b=iv.phi(IV(T.lo))/iv.Phi(IV(T.lo))
    return IV(a.lo,b.hi)
def J_at_tau(t):
    """(u, J(u)) at u=t+s(t), t float array: J(u)=log Phi(t)+s(t)^2/2 (A sec.4); both as intervals."""
    T=IV(t); m=iv.phi(T)/iv.Phi(T)
    return T+m, iv.log(iv.Phi(T))+0.5*m.sqr()
def sigma_lower_chord(E,kp,ta,tb):
    """Lower bound for Sigma(e) (jet/IV in E and in the global C), any trial kp (float array) and taus ta<tb.
       y_p=(1-c)kp, y_2=e-y_p, u=(2y_2+p y_p-b)/S0.  Sigma>=log2+J(u)-y2^2/c-y_p^2/(1-c)  (A eq. for Sigma, sup over y).
       J concave (J''=-mu/V<0) => J(u) >= chord through (ua,J(ua)),(ub,J(ub)) when ua<=u<=ub (checked; else NaN)."""
    yp=(1.0-C)*kp; y2=E-yp
    u=(2.0*y2+float(P)*yp-B0)/S0
    ua,Ja=J_at_tau(ta); ub,Jb=J_at_tau(tb)
    rng=u.c[0] if isinstance(u,Jet) else u
    ok=(rng.lo>=ua.hi)&(rng.hi<=ub.lo)
    slope=(Jb-Ja)/(ub-ua)
    ch=Ja+slope*(u-ua)
    out=LOG2+ch-y2.sqr()/C-(1.0-C)*(kp*kp)
    bad=IV(np.where(ok,0.0,np.nan))
    return out+bad

def tau_quantities(T):
    """One-configuration saddle quantities on a tau-interval T, for all c in the global C (IV)."""
    m=mills_iv(T)
    ulo=(IV(T.lo)+mills_iv(IV(T.lo))).lo; uhi=(IV(T.hi)+mills_iv(IV(T.hi))).hi   # u=tau+s(tau) increasing (u'=V>0)
    u=IV(ulo,uhi)
    V=1.0-m*u
    R=B0+S0*u
    y2=(R-(float(P*(P-2))*(1.0-C)*m)/(2.0*S0))/(2.0+float(P)*(1.0-C)/C)
    kq=m*float(P-2)/(2.0*S0)+y2/C            # = y_p/(1-c)
    yp=(1.0-C)*kq
    e=y2+yp
    Sig=LOG2+iv.log(iv.Phi(T))+0.5*m.sqr()-y2.sqr()/C-(1.0-C)*kq.sqr()
    ybar=2.0*y2/iv.sqrt(C)
    Vy=1.0-(C/A)*(m*u)
    D=ybar+Vy-2.0
    kappa=Vy*(ybar+2.0-Vy)/(2.0-Vy)
    return dict(m=m,u=u,V=V,R=R,y2=y2,yp=yp,e=e,Sig=Sig,ybar=ybar,Vy=Vy,D=D,kappa=kappa,kq=kq)

def path_coeffs(T):
    """Exact q=0 saddle (zeta0,mu0) and first-order derivatives (zeta1,mu1), CE PROOF sec.3."""
    d=tau_quantities(T); m,u,V,R,y2=d['m'],d['u'],d['V'],d['R'],d['y2']
    a=A+C; k=m*u/(V*A); Y=2.0*y2/C
    gam=R+C*Y
    beta=k*R+gam/a
    D1=beta*a/(1.0+a*k)
    z0=m/S0; z1=(V-1.0)*(D1-R)/(V*A)
    m0=-m;  m1=(1.0-V)*(D1-R)/(V*S0)-m*C/A
    zeta0=[z0]*4; zeta1=[z1,-z1,z1,-z1]
    mu0=[m0]*4;  mu1=[m1,m1,-m1,-m1]
    return d,zeta0,zeta1,mu0,mu1,D1
