"""Closed core: reveal grad W(v), grad W(x), Y=Hess W(x) d, where x is the projection of the optimal critical point u and
d is the projection of its dual vector (the block of C^{-1}g belonging to grad W(u)). Pure p, beta=1, S=r m^p.
Unknowns: noise coefficients of x and d on (Z0,Z,ZY), v-part of d, and (q,t,D)=(x.x,x.d,d.d)."""
import numpy as np
from scipy.optimize import fsolve,root
from tower import Phi
from replica import quenched
class C2:
    def __init__(T,p,r,m,E,z):
        a,c,dv,(q,t,D)=np.array(z[:3]),np.array(z[3:6]),z[6],z[7:10]
        f=[lambda s,k=k:np.prod([p-j for j in range(k)])*s**(p-k) if p>=k else 0*s for k in range(5)]; T.f=f
        T.p,T.r,T.m,T.E=p,r,m,E
        K=np.array([[f[1](1.),f[1](m),f[2](m)*dv],[0,f[1](q),f[2](q)*t],[0,0,f[3](q)*t*t+f[2](q)*D]]); K=np.triu(K)+np.triu(K,1).T
        T.K=K; T.L=np.linalg.cholesky(K); x=np.r_[m,a@T.L]; d=np.r_[dv,c@T.L]; v=np.r_[1.,0,0,0]; T.x,T.d,T.v=x,d,v
        T.norm=np.array([x@x-q,x@d-t,d@d-D]); Z=np.column_stack([np.zeros(3),T.L])
        Mx=a[0]*f[2](m)*v+a[1]*f[2](q)*x+a[2]*(f[3](q)*t*x+f[2](q)*d)
        MY=c[0]*f[2](m)*v+a[0]*f[3](m)*dv*v+c[1]*f[2](q)*x+a[1]*f[3](q)*t*x+c[2]*(f[3](q)*t*x+f[2](q)*d)+a[2]*((f[4](q)*t*t+f[3](q)*D)*x+f[3](q)*t*d)
        T.g=np.array([Z[0],Z[1]+Mx,Z[2]+MY]); T.A=T.C([]); T.Q0=T.solve(T.A,T.g.ravel())[1]; T.ld0=np.linalg.slogdet(K)[1]
    def solve(T,A,g): s=np.linalg.pinv(A,rcond=1e-11,hermitian=True)@g; return s,g@s
    def C(T,us):
        k=len(us); n=4+k; e=lambda w:np.r_[w,np.zeros(k)]; v,x,d=map(e,(T.v,T.x,T.d)); I=np.eye(n); f=T.f
        pts=[(v,None),(x,None),(x,d)]+[(u,None) for u in us]
        def G(X,Y): s=X@Y; return f[1](s)*I+f[2](s)*np.outer(Y,X)
        def B(P,Q):
            (X,dx),(Y,dy)=P,Q
            if dx is None and dy is None: return G(X,Y)
            if dy is None: s,h=X@Y,dx@Y; return f[2](s)*h*I+f[3](s)*h*np.outer(Y,X)+f[2](s)*np.outer(Y,dx)
            if dx is None: return B(Q,P).T
            s,h,D=X@Y,X@dx,dx@dx
            return (f[3](s)*h*h+f[2](s)*D)*I+(f[4](s)*h*h+f[3](s)*D)*np.outer(X,X)+f[3](s)*h*(np.outer(dx,X)+np.outer(X,dx))+f[2](s)*np.outer(dx,dx)
        return np.block([[B(P,Q) for Q in pts] for P in pts])
    def F(T,ys,rho=0.,dual=False):
        m,p=T.m,T.p; k=len(ys); mu=p*(T.E-T.r*m**p)+m*p*T.r*m**(p-1); dS=p*T.r*m**(p-1); R=[1-m*m-y@y for y in ys]
        if not np.isfinite(np.array(ys)).all(): return -1e6
        if min(R)<=1e-7: return -1e3*(1-min(R))
        us=np.zeros((k,4+k)); us[:,0]=m; us[:,1:4]=ys; us[0,4]=np.sqrt(R[0])
        if k==2: us[1,4]=rho*np.sqrt(R[1]); us[1,5]=np.sqrt(R[1]*(1-rho**2))
        gu=mu*us; gu[:,0]-=dS; g=np.vstack([np.hstack([T.g,np.zeros((3,k))]),gu]); s,Q=T.solve(T.C(list(us)),g.ravel())
        pts=np.vstack([[T.v,T.x],]); pts=np.hstack([pts,np.zeros((2,k))]); dd=np.r_[T.d,np.zeros(k)]
        kk=np.array([[T.f[1](u@pts[0]),T.f[1](u@pts[1]),T.f[2](u@pts[1])*(u@dd)] for u in us]); S=T.f[1](us@us.T)-kk@np.linalg.solve(T.K,kk.T)
        B=T.f[2](1.); val=.5*sum(np.log(R))+.5*np.log(1-rho**2)+k*(.5*np.log(np.e*B)+Phi(mu/np.sqrt(B)))-.5*np.linalg.slogdet(S)[1]-.5*(Q-T.Q0)
        return (val,s.reshape(3+k,4+k)[3]) if dual else val
def eqs(z,p,r,m,E):
    try: T=C2(p,r,m,E,z)
    except (np.linalg.LinAlgError,FloatingPointError): return np.ones(10)*5
    y=T.x[1:]
    if 1-m*m-y@y<1e-6: return np.ones(10)*5
    h=1e-5; g=[(T.F([y+h*e])-T.F([y-h*e]))/(2*h) for e in np.eye(3)]; _,s=T.F([y],dual=True)
    return np.r_[T.norm,g,s[:4]-T.d]
def start(p,r,m,E,q):
    "rough start from the slice step"
    from tower import tower,Tower
    T=Tower(p,r,m,E,[]); v,y=T.sup(starts=2); mu=p*(E-r*m**p)+m*p*r*m**(p-1)
    return y,mu
def solve(p,r,m,E,q0,tries=40,seed=0):
    rg=np.random.default_rng(seed); sols=[]
    for i in range(tries):
        q=m*m+(q0-m*m)*rg.uniform(.7,1.1); d=rg.normal(size=4)*.3; a=rg.normal(size=3)*.2
        z0=np.r_[a,d[1:],d[0],q,m*d[0],d@d+.05]
        for meth in ('hybr',):
            o=root(eqs,z0,args=(p,r,m,E),method=meth,options=dict(maxfev=1500))
            if np.abs(o.fun).max()<1e-7:
                T=C2(p,r,m,E,o.x); val=T.F([T.x[1:]])
                if not any(abs(val-s[0])<1e-7 for s in sols): sols.append((val,o.x))
    return sols
if __name__=='__main__':
    import sys
    m,E=map(float,sys.argv[1:3]); R=quenched(m,3,1.5,E); out=['%s %s replica %s'%(m,E,[(round(float(a),6),round(float(b),7)) for a,b in R])]
    np.seterr(all='ignore')
    for v,z in solve(3,1.5,m,E,R[0][0]):
        T=C2(3,1.5,m,E,z); P=[T.F([T.x[1:]]*2,rho)-2*v for rho in (-.1,-.02,.02,.1)]
        out.append('  F %.7f q %.6f t %.4f D %.4f consistency %.1e | pair minus twice at -.1,-.02,.02,.1: %s'%(v,z[7],z[8],z[9],(T.p-1)*T.g[1]@T.d-T.g[2]@T.x,np.round(P,6)))
    print('\n'.join(out))
