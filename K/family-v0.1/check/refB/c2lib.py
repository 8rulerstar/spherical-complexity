from core import *
def triple_pts(p,c):
    e=1-p; sp=sqrt(p); s=sqrt(e); co=sqrt((1+c)/2); si=sqrt((1-c)/2)
    return [[sp,mpf(0),mpf(0)],[sp,s*co,s*si],[sp,s*co,-s*si]]
def L2_direct(xi,D,c):
    z,tau,tau2=triple_pts(D['p'],c)
    K3=Kexp(xi,[z,tau,tau2],[D['h'],D['E'],D['E']],[[D['la']*x for x in z],[D['y']*x for x in tau],[D['y']*x for x in tau2]],[D['la'],D['y'],D['y']])
    return K3-2*D['T']
def pair_T(xi,D):
    p=D['p']; tau=[mpf(1),mpf(0)]; z=[p,sqrt(p-p*p)]
    return Kexp(xi,[tau,z],[D['E'],D['h']],[[D['y']*x for x in tau],[D['la']*x for x in z]],[D['y'],D['la']])
def one_c(xi,D):
    z=[sqrt(D['p'])]
    return Kexp(xi,[z],[D['h']],[[D['la']*z[0]]],[D['la']])
def Gfun(c,R,n,w):
    r=(1-c)*R; N=n+1/n; er=exp(-r)
    Db=1-er*er+2*r*er; Dd=er*(1-er)/Db
    return log(1-c*c)/2+(w/2)*c*c/(1+c*c)-log(1-er*er)/2+N*N*Dd
def om(n): return 1/(4*n*n)+log(n)-n*n/4
# closed form (1.9), exact model, built from two independent fields f_a, g with my own conditional-Gaussian algebra
def L2_closed(xi,D,c):
    a,b,rho=xi.a,xi.b,xi.rho
    xa=Fam(a,rho,b); xa.c=[(a,(1-rho)/a)]; xg=Fam(a,rho,b); xg.c=[(b,rho/b)]
    p=D['p']; q=p+(1-p)*c
    z,tau,tau2=triple_pts(p,c)
    def cross(u,v): return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]
    s1=sqrt(1-q*q); t1=[(tau2[i]-q*tau[i])/s1 for i in range(3)]; t2=[(tau[i]-q*tau2[i])/s1 for i in range(3)]
    nn=[x/s1 for x in cross(tau,tau2)]
    O=[mpf(0)]*3
    # functional = list of (field, x, c, w)
    def C(F1,F2):
        r=mpf(0)
        for (f1,x,c1,w1) in F1:
            for (f2,y,c2,w2) in F2:
                if f1==f2: r+=cov(xa if f1=='a' else xg,(x,c1,w1),(y,c2,w2))
        return r
    both=lambda x,c1,w1:[('a',x,c1,w1),('g',x,c1,w1)]
    def X(pt,tt): return [[('a',pt,mpf(1),O)],[('g',pt,mpf(1),O)],both(pt,mpf(0),tt),both(pt,mpf(0),nn)]
    E3=[[mpf(int(i==j)) for j in range(3)] for i in range(3)]
    Z=[both(z,mpf(1),O)]+[both(z,mpf(0),E3[j]) for j in range(3)]
    zd=matrix([D['h']]+[D['la']*x for x in z])
    SZ=matrix(4,4)
    for i in range(4):
        for j in range(4): SZ[i,j]=C(Z[i],Z[j])
    def cond(Xs,dat):
        k=len(Xs); Cxz=matrix(k,4); Sx=matrix(k,k)
        for i in range(k):
            for j in range(4): Cxz[i,j]=C(Xs[i],Z[j])
            for j in range(k): Sx[i,j]=C(Xs[i],Xs[j])
        SZi=SZ**-1; W=SZi*Cxz.T
        mean=Cxz*(SZi*zd)
        return Sx-Cxz*W, matrix(dat)-mean
    gam=(D['y']-a*D['E'])/(b-a); Fv=(b*D['E']-D['y'])/(b-a)
    X1=X(tau,t1); X2=X(tau2,t2)
    Xp=[X1[i]+X2[i] for i in range(4)]
    Sp,vp=cond(Xp,[2*Fv,2*gam,0,0]); Sp=Sp/2; v=vp/2
    # pair at c-independent geometry: tau, z in the plane; e=(z-p tau)/sqrt(p-p^2)
    e=[(z[i]-p*tau[i])/sqrt(p-p*p) for i in range(3)]
    X0=[[('a',tau,mpf(1),O)],[('g',tau,mpf(1),O)],both(tau,mpf(0),e)]
    S0,v0=cond(X0,[Fv,gam,0])
    kap=(xi(1,q)-D['a'])/(1-D['a'])
    return log(1-c*c)/2-log(1-kap*kap)/2+(v0.T*lu_solve(S0,v0))[0]-(v.T*lu_solve(Sp,v))[0]
