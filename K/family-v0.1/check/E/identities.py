"""Checks Sections 2 and 3 of the paper against the definition of the exponent K, eq. (2.1), with explicit points
in R^2 or R^3 and a covariance matrix built entry by entry. High precision, not interval arithmetic."""
from mpmath import mp, mpf, matrix, log, sqrt, lu_solve, det, diff, eye
mp.dps = 50
MIX = [(4,40,'.15',('.892','.904','.9097')),(3,20,'.2',('.7905','.81','.823')),(3,100,'.03',('.931','.943')),(4,60,'.12',('.906','.92')),(3,30,'.15',('.83','.855')),(4,100,'.06',('.936','.948'))]
class Mix:
    def __init__(s,a,b,c):
        c=mpf(c);n=a+c*b;s.c=[(a,1/n),(b,c/n)]
    def __call__(s,j,q):
        r=mpf(0)
        for k,w in s.c:
            for i in range(j): w=w*(k-i)
            r+=w*q**(k-j)
        return r
def theta(V,x):   # semicircle log-potential
    x=abs(x)
    if x<=2*sqrt(V): return x*x/(4*V)-mpf(1)/2+log(V)/2
    t=(x-sqrt(x*x-4*V))/(2*V); return V*t*t/2-log(t)
def dot(u,w): return sum((a*b for a,b in zip(u,w)),mpf(0))
def cov(xi,X,Y):   # N Cov of D f(x), D' f(y); D = (c, w): c f + w.grad f
    (x,c,w),(y,d,z)=X,Y;q=dot(x,y)
    return c*d*xi(0,q)+c*xi(1,q)*dot(z,x)+d*xi(1,q)*dot(w,y)+xi(1,q)*dot(w,z)+xi(2,q)*dot(w,y)*dot(z,x)
def K(xi,pts,vals,mus,grads=None):   # span = whole coordinate space; grad f(x_i)=mu_i x_i unless given; mus: multipliers
    n=len(pts);dim=len(pts[0]);F=[];d=[]
    for i,x in enumerate(pts):
        g=[mus[i]*c for c in x] if grads is None else grads[i]
        F.append((x,mpf(1),[mpf(0)]*dim));d.append(vals[i])
        for j in range(dim): F.append((x,mpf(0),[mpf(int(j==k)) for k in range(dim)]));d.append(g[j])
    S=matrix(len(F))
    for i in range(len(F)):
        for j in range(len(F)): S[i,j]=cov(xi,F[i],F[j])
    dv=matrix(d);Q=(dv.T*lu_solve(S,dv))[0]
    G=matrix(n);A=matrix(n)
    for i in range(n):
        for j in range(n): G[i,j]=dot(pts[i],pts[j]);A[i,j]=xi(1,G[i,j])
    return mpf(n)/2+sum(theta(xi(2,dot(x,x)),m) for x,m in zip(pts,mus))+log(det(G))/2-log(det(A))/2-Q/2
def data(xi,p):
    a,v,X,X1,B=xi(1,p),xi(2,p),xi(0,p),xi(0,mpf(1)),xi(2,mpf(1));th=X/(p*a)
    lo,hi=mpf(10)**-9,th/(1-th);F=lambda u:-log(u)-(1-u)-th*(1-u)**2/u
    for _ in range(170):
        c=(lo+hi)/2
        if F(c)<0: lo=c
        else: hi=c
    u=lo;t=sqrt(p*u/a);m=(1-p)/((1-a)*t);be=(t-m)/(1-p);b0=(1-u)/(a*t)
    E=b0*X+be*(X1-X)+m;T=log(t/m)/2-be*(be*(X1-X)+m-a*t)/2
    return dict(u=u,t=t,m=m,be=be,b0=b0,E=E,T=T,h=b0*X+a*t,la=1/t+v*t,y=1/m+B*m)
def pair(k,p): return [[mpf(1),mpf(0)],[k,sqrt(p-k*k)]]
def triple(q,p):   # z, tau, tau'
    z=[sqrt(p),mpf(0),mpf(0)];r=sqrt(1-p);c=(q-p)/(1-p);return [z,[sqrt(p),r,mpf(0)],[sqrt(p),r*c,r*sqrt(1-c*c)]]
if __name__=='__main__':
    worst=mpf(0);n=0;e=mpf(10)**-16
    def zero(x,tol,name):
        global worst,n;n+=1;worst=max(worst,abs(x)/tol);assert abs(x)<tol,(name,x)
    for a,b,c,ps in MIX:
        xi=Mix(a,b,c)
        for p in map(mpf,ps):
            D=data(xi,p);h,la,E,y=D['h'],D['la'],D['E'],D['y'];one=lambda h,la:K(xi,[[sqrt(p)]],[h],[la])
            two=lambda k,y:K(xi,pair(k,p),[E,h],[y,la]);d1=lambda f,x:(f(x+e)-f(x-e))/(2*e)
            assert D['m']*sqrt(xi(2,mpf(1)))<1 and D['t']*sqrt(xi(2,p))<1 and 0<D['b0']<D['be']
            zero(one(h,la),1e-40,'c=0');zero(d1(lambda x:one(h,x),la),1e-24,'c_lambda');zero(d1(lambda x:one(x,la),h)+D['b0'],1e-24,'c_h')
            zero(two(p,y)-D['T'],1e-38,'T');zero(d1(lambda x:two(p,x),y),1e-22,'T_y');zero(d1(lambda k:two(k,y),p),1e-20,'T_k')
            L1=lambda q:K(xi,[[sqrt(p),mpf(0)],[q/sqrt(p),sqrt(p-q*q/p)]],[h,h],[la,la]);L2=lambda q:K(xi,triple(q,p),[h,E,E],[la,y,y])-2*D['T']
            zero(L1(mpf(0)),1e-38,'L1');zero(d1(L1,mpf(0)),1e-20,'L1 prime');zero(L2(p),1e-36,'L2');zero(d1(L2,p),1e-18,'L2 prime')
    print(n,'identities checked, largest residual / tolerance',mp.nstr(worst,3))
