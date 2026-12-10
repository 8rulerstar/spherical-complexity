# Interval-jet implementation of the pair-exponent upper bound and the annealed lower bound, (c,p)=(0.9,4), b=0.
# Formulas: ../PROOF.md sec.3 (= second-moment/PROOF.md Prop P2 with the strong-concavity bound).
import numpy as np, iv
from iv import IV, const
from jet import Jet, Phi2, Phi2_grad
C=const('0.9'); P=4; B0=0.0
A=C+(1.0-C)*(P/2.0)                 # xi'(1)
BB=C+(1.0-C)*(P*(P-1)/2.0)          # xi''(1)
S0=iv.sqrt(A)
LOG2=iv.log(IV(2.0))
SG=[1.0,-1.0]

def xis(Q):
    """xi(q), xi'(q) as jets; component-wise first and second derivatives."""
    xi=C*Q.sqr()*0.5+(1.0-C)*_pw(Q,P)*0.5
    xi1=C*Q+(1.0-C)*_pw(Q,P-1)*(P/2.0)
    return xi,xi1
def _pw(Q,n):
    r=Q
    for _ in range(n-1): r=r*Q
    return r
def comp(Q,k,ck):
    """A_k,B_k (constants) and a_k(q)=xi_k'(q), b_k(q)=xi_k''(q) as jets; xi_k=ck q^k/2."""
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
    """Upper bound jet for Psi(q;e):  log2+H(w)+G(t,mu)+1/2 (gb-zeta)^T C (gb-zeta),  t=m_c+C zeta.
       zeta: 4 jets/IVs (order h+,h-,h'+,h'-), mu: 4 (mu_{+h},mu_{+h'},mu_{-h},mu_{-h'})."""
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
def sigma_lower(E,tau1):
    """Lower bound jet for Sigma(e): trial tau1 (float array), y chosen so that u(y)=U1:=upper(tau1+s(tau1))."""
    m1=mills_iv(IV(tau1)); u1=IV(tau1)+m1; U1=IV(u1.hi)
    J1=iv.log(iv.Phi(IV(tau1)))+0.5*m1.sqr()
    J1=IV(J1.lo)                         # J(U1) >= J(u(tau1)) = log Phi(tau1)+s^2/2
    R1=B0+S0*U1
    y2=(E*float(P)-R1)/float(P-2); yp=E-y2
    return LOG2+J1-y2.sqr()/C-yp.sqr()/(1.0-C)

def tau_quantities(T):
    """Exact one-configuration saddle quantities on a tau-interval T (natural extension except monotone s, u)."""
    m=mills_iv(T)
    u=IV(T.lo+0.0)+IV(m.hi)              # placeholder replaced below
    ulo=(IV(T.lo)+mills_iv(IV(T.lo))).lo; uhi=(IV(T.hi)+mills_iv(IV(T.hi))).hi   # u=tau+s(tau) increasing (u'=V>0)
    u=IV(ulo,uhi)
    V=1.0-m*u
    R=B0+S0*u
    y2=(R-(float(P*(P-2))*(1.0-C)*m)/(2.0*S0))/(2.0+float(P)*(1.0-C)/C)
    yp=(1.0-C)*(m*float(P-2)/(2.0*S0)+y2/C)
    e=y2+yp
    Sig=LOG2+iv.log(iv.Phi(T))+0.5*m.sqr()-y2.sqr()/C-yp.sqr()/(1.0-C)
    ybar=2.0*y2/iv.sqrt(C)
    Vy=1.0-(C/A)*(m*u)
    D=ybar+Vy-2.0
    kappa=Vy*(ybar+2.0-Vy)/(2.0-Vy)
    return dict(m=m,u=u,V=V,R=R,y2=y2,yp=yp,e=e,Sig=Sig,ybar=ybar,Vy=Vy,D=D,kappa=kappa)

def path_coeffs(T):
    """Exact q=0 saddle (zeta0,mu0) and first-order derivatives (zeta1,mu1), PROOF.md sec.2."""
    d=tau_quantities(T); m,u,V,R,y2=d['m'],d['u'],d['V'],d['R'],d['y2']
    a=A+C; k=m*u/(V*A); Y=2.0*y2/C
    gam=R+C*Y
    beta=k*R+gam/a
    D1=beta*a/(1.0+a*k)                       # Delta_1 (block-difference derivative of t)
    z0=m/S0; z1=(V-1.0)*(D1-R)/(V*A)
    m0=-m;  m1=(1.0-V)*(D1-R)/(V*S0)-m*C/A
    zeta0=[z0]*4; zeta1=[z1,-z1,z1,-z1]
    mu0=[m0]*4;  mu1=[m1,m1,-m1,-m1]
    return d,zeta0,zeta1,mu0,mu1,D1
