# independent implementation (referee B). Everything from definitions in [E] (32-energy-exponent).
from mpmath import mp, mpf, matrix, log, sqrt, exp, lu_solve, det, findroot
mp.dps = 60
class Fam:
    def __init__(s,a,rho,b):
        s.a=a; s.b=b; s.rho=mpf(rho); s.c=[(a,(1-s.rho)/a),(b,s.rho/b)]
    def __call__(s,j,q):
        q=mpf(q); r=mpf(0)
        for k,w in s.c:
            for i in range(j): w=w*(k-i)
            r+=w*q**(k-j)
        return r
def usolve(th):
    # root in (0,1) of -log u-(1-u)-th(1-u)^2/u ; F increases on (0,th/(1-th)), then decreases to F(1)=0 -> root in (0, th/(1-th))
    F=lambda u:-log(u)-(1-u)-th*(1-u)**2/u
    lo=mpf(10)**-12; hi=th/(1-th)
    assert F(lo)<0<F(hi)
    for _ in range(60):
        c=(lo+hi)/2
        if F(c)<0: lo=c
        else: hi=c
    u=findroot(F,(lo+hi)/2)   # Newton polish to working precision
    assert lo<=u<=hi and abs(F(u))<mpf(10)**(-mp.dps+8)
    return u
def wconst(a):
    ua=usolve(mpf(1)/a); return ua*(a-1), ua
def data(xi,p):
    p=mpf(p)
    a,v,X,X1,B=xi(1,p),xi(2,p),xi(0,p),xi(0,1),xi(2,1)
    u=usolve(X/(p*a)); t=sqrt(p*u/a); m=(1-p)/((1-a)*t); be=(t-m)/(1-p); b0=(1-u)/(a*t)
    E=b0*X+be*(X1-X)+m; T=log(t/m)/2-be*(be*(X1-X)+m-a*t)/2
    return dict(p=p,a=a,v=v,X=X,X1=X1,B=B,u=u,t=t,m=m,be=be,b0=b0,E=E,T=T,h=b0*X+a*t,la=1/t+v*t,y=1/m+B*m,
                n=m*sqrt(B),eps=1-p,R=xi.b*(1-p),M=m/(1-p))
def theta(V,x):
    x=abs(x)
    if x<=2*sqrt(V): return x*x/(4*V)-mpf(1)/2+log(V)/2
    z=(x-sqrt(x*x-4*V))/(2*V); return V*z*z/2-log(z)
def dot(u,w): return sum((a*b for a,b in zip(u,w)),mpf(0))
def cov(xi,F1,F2):
    # functional (x,c,w) = c f(x)+w.grad f(x);  N*Cov
    (x,c,w),(y,d,z)=F1,F2; q=dot(x,y)
    return c*d*xi(0,q)+d*xi(1,q)*dot(w,y)+c*xi(1,q)*dot(z,x)+xi(2,q)*dot(w,y)*dot(z,x)+xi(1,q)*dot(w,z)
def Kexp(xi,pts,vals,grads,mus,retsrc=False):
    # eq (2.1) of [E]; span = coordinate space R^dim; grads = prescribed in-span gradient vectors
    n=len(pts); dim=len(pts[0]); F=[]; d=[]
    for i,x in enumerate(pts):
        F.append((x,mpf(1),[mpf(0)]*dim)); d.append(vals[i])
        for j in range(dim):
            F.append((x,mpf(0),[mpf(int(j==k)) for k in range(dim)])); d.append(grads[i][j])
    S=matrix(len(F))
    for i in range(len(F)):
        for j in range(i,len(F)): S[i,j]=S[j,i]=cov(xi,F[i],F[j])
    dv=matrix(d); sol=lu_solve(S,dv); Q=(dv.T*sol)[0]
    G=matrix(n); A=matrix(n)
    for i in range(n):
        for j in range(n): G[i,j]=dot(pts[i],pts[j]); A[i,j]=xi(1,G[i,j])
    val=mpf(n)/2+sum(theta(xi(2,dot(x,x)),mu) for x,mu in zip(pts,mus))+log(det(G))/2-log(det(A))/2-Q/2
    return (val,sol,F) if retsrc else val
def find_eps(xi,cond,lo,hi,it=200):
    # bisection for sign change of cond(eps) (cond(lo)<0<cond(hi))
    lo=mpf(lo); hi=mpf(hi)
    assert cond(lo)<0<cond(hi),(cond(lo),cond(hi))
    for _ in range(it):
        c=(lo+hi)/2
        if cond(c)<0: lo=c
        else: hi=c
    return (lo+hi)/2
def branch_pts(xi,ntop='.9'):
    """near branch: eps where n=ntop (first upward crossing scanning R upward from 2) and the T=0 point below it (last - to + change)."""
    b=xi.b; ntop=mpf(ntop)
    R=mpf(2); prev=None; eT=None; 
    while True:
        e=R/b; D=data(xi,1-e)
        if prev is not None:
            if prev[1]<0<=D['T']: eT=(prev[0],e)
            if prev[2]<ntop<=D['n']: en=(prev[0],e); break
        prev=(e,D['T'],D['n']); R*=mpf('1.03')
        assert e<mpf('.3')
    en9=find_eps(xi,lambda e:data(xi,1-e)['n']-ntop,en[0],en[1],it=mp.prec+10)
    if eT is None: return None,en9
    eT0=find_eps(xi,lambda e:data(xi,1-e)['T'],eT[0],eT[1],it=mp.prec+10)
    return eT0,en9
