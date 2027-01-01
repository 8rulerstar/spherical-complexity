# m9_parsec: independent implementation from the manuscript formulas only.
from mpmath import mp, mpf, sqrt, log, matrix, findroot, lu_solve, pi
mp.dps = 60

class Data:
    def __init__(s, a, rho, b, p):
        a=int(a); b=int(b); rho=mpf(rho); p=mpf(p)
        s.a,s.b,s.rho,s.p=a,b,rho,p
        s.xi  = lambda q: (1-rho)/a*q**a + rho/b*q**b
        s.xi1 = lambda q: (1-rho)*q**(a-1) + rho*q**(b-1)
        s.xi2 = lambda q: (1-rho)*(a-1)*q**(a-2) + rho*(b-1)*q**(b-2)
        th = s.xi(p)/(p*s.xi1(p))
        Phi = lambda u: -log(u)-(1-u)-th*(1-u)**2/u
        lo,hi=mpf('1e-9'),mpf('0.9')   # Phi(lo)<0<Phi(hi); the root is far from 1 because theta<1/2
        assert Phi(lo)<0<Phi(hi)
        for _ in range(40):
            mid=(lo+hi)/2
            if Phi(mid)<0: lo=mid
            else: hi=mid
        s.u = findroot(Phi, (lo+hi)/2)
        assert lo<=s.u<=hi and abs(Phi(s.u))<mpf(10)**(-(mp.dps-10))
        x1=s.xi1(p)
        s.t = sqrt(p*s.u/x1); s.m=(1-p)/((1-x1)*s.t); s.beta=(s.t-s.m)/(1-p)
        s.b0=(1-s.u)/(x1*s.t)
        s.B = (1-rho)*(a-1)+rho*(b-1); s.v=s.xi2(p)
        s.T = log(s.t/s.m)/2 - s.beta/2*(s.beta*(s.xi(1)-s.xi(p))+s.m-x1*s.t)
        s.E = s.b0*s.xi(p)+s.beta*(s.xi(1)-s.xi(p))+s.m
        s.h = s.b0*s.xi(p)+x1*s.t; s.lam=1/s.t+s.v*s.t; s.n=s.m*sqrt(s.B)
        s.eps=1-p; s.R=b*s.eps
        # Euler data
        s.Hg=(p*s.lam-a*s.h)/(b-a); s.Ha=s.h-s.Hg
        s.alpha=(1-rho)/a
        s.uo=s.Ha/sqrt(s.alpha*p**a); s.g2=b*s.Hg**2/(rho*p**b)
        s.V=(1-rho)*(a-1)*p**(a-2); s.gam=rho*p**(b-a)/(1-rho)
        s.that=s.Hg/(rho*p**(b-1)); s.e=p*s.b0/(b*s.t)
        s.lamo=a*s.Ha/p; s.lamV=1/s.t+s.V*s.t; s.Ks=1/s.t-s.V*s.t; s.wp=s.V*s.t**2

def theta(V,x):
    z=(x-sqrt(x*x-4*V))/(2*V)   # smaller root, x>=2 sqrt V
    return V*z*z/2-log(z)

def cval(d):   # c(h,lambda) of [E], one point
    p=d.p; x1=d.xi1(p)
    M=matrix([[d.xi(p),p*x1],[p*x1,p*x1+p*p*d.v]]); dd=matrix([d.h,p*d.lam])
    return mpf(1)/2+theta(d.v,d.lam)+log(p/x1)/2-(dd.T*lu_solve(M,dd))[0]/2

def L1_def(d,q):
    """Lone(q) from the definition: 6x6 covariance of value, radial, tangential derivative at z, z'."""
    p=d.p; r=q/p; s=sqrt(1-r*r); sp=sqrt(p)
    z=(sp,mpf(0)); zz=(sp*r,sp*s)
    F=[(1,(0,0),z),(0,(1,0),z),(0,(0,1),z),
       (1,(0,0),zz),(0,(r,s),zz),(0,(s,-r),zz)]
    dot=lambda A,Bv: A[0]*Bv[0]+A[1]*Bv[1]
    def cov(f1,f2):
        c,w,x=f1; c2,w2,y=f2; qq=dot(x,y)
        return c*c2*d.xi(qq)+c*d.xi1(qq)*dot(w2,x)+c2*d.xi1(qq)*dot(w,y)+d.xi1(qq)*dot(w,w2)+d.xi2(qq)*dot(w,y)*dot(w2,x)
    S=matrix(6,6)
    for i in range(6):
        for j in range(6): S[i,j]=cov(F[i],F[j])
    dd=matrix([d.h,sp*d.lam,0,d.h,sp*d.lam,0])
    Q2=(dd.T*lu_solve(S,dd))[0]
    Kp=1+2*theta(d.v,d.lam)+log(p*p-q*q)/2-log(d.xi1(p)**2-d.xi1(q)**2)/2-Q2/2
    return Kp-2*cval(d)

def parts(d,sig):
    """closed form (par-closed) as a function of sigma=1-x^2 (so that tiny sigma is exact)."""
    a,b,p=d.a,d.b,d.p; x=sqrt(1-sig)
    rh=(x**(a-1)-d.gam*x**(b-1))/(1+d.gam)
    ma=a*x**(a-1)*d.Ha/(1+x**a); mg=b*x**(b-1)*d.Hg/(1-x**b)
    D2=1-x**(2*a-2)+(a-1)*x**(a-2)*sig
    Wa=d.alpha*a*p**a/2*D2/(1+x**a)
    Wg=d.rho*p**b/2*(1+x**b-(b-1)*x**(b-2)*sig-b*x**(2*b-2)*sig/(1-x**b))
    return dict(x=x,rh=rh,ma=ma,mg=mg,D2=D2,Wa=Wa,Wg=Wg)

def L1_closed(d,sig):
    P=parts(d,sig); x=P['x']; a,b=d.a,d.b
    m=P['mg']-P['ma']; W=P['Wa']+P['Wg']
    return log(sig/(1-P['rh']**2))/2+d.uo**2*x**a/(1+x**a)-d.g2*x**b/(1-x**b)-sig*m*m/(2*W)

def Qa(d,x):
    a=d.a
    D2=1-x**(2*a-2)+(a-1)*x**(a-2)*(1-x*x)
    return log((1-x*x)/(1-x**(2*a-2)))/2+d.uo**2*(x**a-x**(2*a-2))/D2

def Ups(V,t,K,s):
    lamV=1/t+V*t
    return -log(V*t*t)/2+mpf(1)/2+V*t*t/2-log(1+K/(V*s))/2-K*s/2-(K-lamV)**2/(4*V)

def Kplus(V,t,s):
    lamV=1/t+V*t; B_=2*V*s-lamV; C_=V*(s-t)*(V*s-1/t)
    return (-B_+sqrt(B_*B_-4*C_))/2

def find_points(a,rho,b,npts=3):
    """points p with T>0 and n<1 (the set I_b up to eps_*, delta), by scanning eps."""
    out=[]
    lo,hi=None,None
    from mpmath import mpf
    grid=[mpf(k)/(40*sqrt(b)) for k in range(2,400)]
    ok=[]
    for e in grid:
        try: d=Data(a,rho,b,1-e)
        except Exception: continue
        if d.T>0 and d.n<1 and d.t**2*d.v<1: ok.append(e)
    if not ok: return []
    idx=[int(round(i*(len(ok)-1)/(npts-1))) for i in range(npts)] if len(ok)>=npts else range(len(ok))
    return [Data(a,rho,b,1-ok[i]) for i in idx]
