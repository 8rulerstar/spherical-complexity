from core import *
from mpmath import eigsy, cholesky
def Tex(xi,D,k,yp,hp,lp,rhop):
    """pair exponent T(E,y',k,h',l',rho') of [E] sec 2.2, from the definition (2.1)."""
    p=D['p']; r=sqrt(p-k*k); sp=sqrt(p)
    tau=[mpf(1),mpf(0)]; z=[k,r]; xh=[r/sp,-k/sp]
    gz=[lp*z[i]/sp+rhop*xh[i] for i in range(2)]
    mu=lp/sp-k*rhop/(r*sp)
    return Kexp(xi,[tau,z],[D['E'],hp],[[yp,mpf(0)],gz],[yp,mu])
def c1pt(xi,D,hp,lam):
    z=[sqrt(D['p'])]
    return Kexp(xi,[z],[hp],[[lam*z[0]]],[lam])
def hplus(xi,D,lam):
    """largest h' with c(h',lam)=0 (c is a concave quadratic in h')"""
    f0,f1,f2=c1pt(xi,D,mpf(0),lam),c1pt(xi,D,mpf(1),lam),c1pt(xi,D,mpf(-1),lam)
    A=(f1+f2)/2-f0; Bq=(f1-f2)/2; disc=Bq*Bq-4*A*f0
    if disc<0: return None
    return (-Bq-sqrt(disc))/(2*A)     # A<0 -> larger root
def consts(xi):
    a=xi.a; rho=xi.rho; w,ua=wconst(a); t0=sqrt(ua/(1-rho)); va=(1-rho)*(a-1)
    return dict(w=w,ua=ua,t0=t0,va=va,al=(1-rho)/a,L0=sqrt(w)+1/sqrt(w),h0=(1-ua)/(a*t0)+(1-rho)*t0)
def psi(kap,w): return log(1-2*kap)/2+kap+w*kap*kap
def kappa_a(w): return min(mpf(1)/4,(1-w)/(2*w))
def Phi0(n,kap,sig,eta,r,C):
    w=C['w']; nu=1-2*kap; Yn=n+1/n; g=lambda Y:theta(mpf(1),Y)-Y*Y/2
    br=mpf(1)/2-sig/w-(1+w)*kap/w-r*sqrt(nu/w)-eta/(C['va']*C['t0'])
    return log(nu)/2+g(Yn+n*sig)-g(Yn)+theta(mpf(1),C['L0']-r/sqrt(nu))-theta(mpf(1),C['L0'])+w/4-(w/nu**2)*br**2
def scaled(xi,D,C,kap,sig,eta,r,hg=None):
    """(k,y',h',l',rho') from scaled variables; l' from hg (H_g=sd*hg); hg=None -> hg=0 (Euler relation of pure a)"""
    p=D['p']; e=D['eps']; a=xi.a; b=xi.b
    k=p+kap*e; yp=sqrt(D['B'])*(D['n']+1/D['n']+D['n']*sig); hp=D['h']+e*eta; rp=sqrt(e*C['va'])*r
    sd=sqrt(xi.rho/b*p**b); Hg=0 if hg is None else sd*hg
    lp=(a*hp+(b-a)*Hg)/sqrt(p)
    return k,yp,hp,lp,rp
class Dual:
    """all quantities of P3 (4.1)-(4.6), (5.1)-(5.3) at fixed k, built from covariances directly."""
    def __init__(s,xi,D,k):
        a,b,rho=xi.a,xi.b,xi.rho; p=D['p']; s.xi=xi; s.D=D; s.k=k
        xa=Fam(a,rho,b); xa.c=[(a,(1-rho)/a)]; xg=Fam(a,rho,b); xg.c=[(b,rho/b)]
        r=sqrt(p-k*k); sp=sqrt(p); tau=[mpf(1),mpf(0)]; z=[k,r]; xh=[r/sp,-k/sp]; e=[mpf(0),mpf(1)]; O=[mpf(0),mpf(0)]
        def C(F1,F2):
            return sum((cov(xa if f1=='a' else xg,(x,c1,w1),(y,c2,w2)) for (f1,x,c1,w1) in F1 for (f2,y,c2,w2) in F2 if f1==f2),mpf(0))
        both=lambda x,c1,w1:[('a',x,c1,w1),('g',x,c1,w1)]
        Xt=[both(tau,mpf(1),O),both(tau,mpf(0),tau),both(tau,mpf(0),e)]
        Xex=Xt+[both(z,mpf(1),O),both(z,mpf(0),xh)]
        Xred=Xt+[[('a',z,mpf(1),O)],[('a',z,mpf(0),xh)]]
        gz=[('g',z,mpf(1),O)]
        Pred=matrix(5,5); Pex=matrix(5,5); vg=C(gz,gz); cg=[C(X,gz) for X in Xex]
        for i in range(5):
            for j in range(5):
                Pred[i,j]=C(Xred[i],Xred[j]); Pex[i,j]=C(Xex[i],Xex[j])-cg[i]*cg[j]/vg
        s.Pred=Pred; s.Pex=Pex; s.sd=sqrt(rho/b*p**b)
        s.epsv=matrix([s.sd*(k/p)**b*x for x in (1,b,b*r/k,0,0)])
        s.epsv_cov=matrix([cg[i]/sqrt(vg) for i in range(5)])   # should equal epsv + (0,0,0,sd,0)
        s.th1=sqrt((s.epsv.T*lu_solve(Pred,s.epsv))[0])
        L=cholesky(Pred); Li=L**-1; Mm=Li*(Pex-Pred)*Li.T; Mm=(Mm+Mm.T)/2
        ev=eigsy(Mm,eigvals_only=True); s.delp=max(abs(x) for x in ev)
        s.vth=s.th1+s.delp; vp=1-s.vth; s.vp=vp
        al=(1-rho)/a; s.al=al; E,y,h,la,t,m,B=D['E'],D['y'],D['h'],D['la'],D['t'],D['m'],D['B']
        s.Hg0=(p*la-a*h)/(b-a); s.Ha0=h-s.Hg0; s.hg0=s.Hg0/s.sd
        s.g0=(y-a*E)/(b-a); s.Ly=m-vp*b*s.g0/(rho*(b-a)); s.ga=-(b-a)*s.Ly
        ss=(p-k*k)/p; s.ch_=(k/p)**a; s.cr=(k/p)**(a-1)*sqrt(ss); s.cmu=k/(sp*r)
        s.v10=E-s.g0-s.ch_*s.Ha0; s.LH=t*a/p-vp*s.Ha0/(al*p**a); s.CH=s.LH+s.ga*s.ch_; s.Cr=-t*s.cmu+s.ga*s.cr
        s.cg=t*b*s.sd/p-vp*s.hg0-s.CH*s.sd; s.chh=vp*b/(rho*(b-a)**2)-1/(2*B)
        s.Sig11=al*(1-(1-ss)**a-a*ss*(1-ss)**(a-1))
        # Sig11 from covariances: Var(f_a(tau) | f_a(z), d_xh f_a(z))
        fa=[('a',tau,mpf(1),O)]; Z1=[('a',z,mpf(1),O)]; Z2=[('a',z,mpf(0),xh)]
        s.Sig11_cov=C(fa,fa)-C(fa,Z1)**2/C(Z1,Z1)-C(fa,Z2)**2/C(Z2,Z2); s.Z12=C(Z1,Z2)
        vol=log((p-k*k)/(D['a']-xi(1,k)**2))/2
        s.Psi=1+theta(B,y)+theta(D['v'],la)+vol-D['T']-(vp/2)*(s.g0**2*b/rho+s.hg0**2+s.Ha0**2/(al*p**a))-s.ga*s.v10+s.ga**2*s.Sig11/(2*vp)
        s.Psitot=s.Psi+s.cg**2/(2*vp)
    def rhs(s,yp,hp,rhop):
        return s.Psitot-(s.chh/2)*(yp-s.D['y'])**2-s.CH*(s.D['h']-hp)-abs(s.Cr)*abs(rhop)
    def Qparts(s,yp,hp,lp,rhop):
        """(hg, d) Euler coordinates and the decomposition (4.1) value, Q_red"""
        xi=s.xi; a,b=xi.a,xi.b; p=s.D['p']
        Hg=(sqrt(p)*lp-a*hp)/(b-a); Ha=hp-Hg; hg=Hg/s.sd
        d=matrix([s.D['E'],yp,0,Ha,rhop]); dd=d-hg*s.epsv
        return hg, hg**2+(dd.T*lu_solve(s.Pex,dd))[0], (d.T*lu_solve(s.Pred,d))[0]
