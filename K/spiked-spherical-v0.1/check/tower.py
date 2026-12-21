"""Conditional first moment after revealing the noise gradient at n+1 adaptively chosen points.
Pure p, beta=1, S=r m^p. x_0=v, x_{i+1}=m v+(projection on Z_0..Z_i of the current optimal critical point), G_i=grad W(x_i)=Z_i+sum_l a_{il} xi''(x_i.x_l) x_l (state evolution, heuristic here).
n=-1: annealed. n=0: slice bound. Floating point, no proof."""
import numpy as np
from scipy.optimize import minimize
def Phi(x):
    x=abs(x)
    if x<=2: return x*x/4-.5
    s=np.sqrt(x*x-4); return x*x/4-.5-(x*s/4-np.log((x+s)/2))
class Tower:
    def __init__(T,p,r,m,E,rows,axis=None):
        "rows[i]: coefficients of x_{i+1} on Z_0..Z_i"
        T.p,T.r,T.m,T.E=p,r,m,E; n=len(rows)
        T.n=n+1; P=T.n; T.d1=lambda s:p*s**(p-1); T.d2=lambda s:p*(p-1)*s**(p-2)
        # coordinates: x_i = c_i v + sum_l a_il Z_l ; K=Gram(Z)
        c=np.array([1.]+(list(axis) if axis is not None else [m]*n)); a=np.zeros((P,P)); K=np.zeros((P,P)); X=np.zeros((P,P))
        for i in range(P):
            if i: a[i,:i]=rows[i-1]
            for j in range(i+1): X[i,j]=X[j,i]=c[i]*c[j]+a[i,:i]@K[:i,:j]@a[j,:j] if j else c[i]*c[j]
            for j in range(i+1): K[i,j]=K[j,i]=T.d1(X[i,j])
        T.c,T.a,T.K,T.X=c,a,K,X; T.L=np.linalg.cholesky(K)
        # orthonormal basis: v, e_0..e_{P-1} with Z=L e
        T.xs=np.column_stack([c,a@T.L]); Z=np.column_stack([np.zeros(P),T.L])
        T.G=Z+(a*T.d2(X))@T.xs
        T.Q0=T.quad(T.xs,T.G); T.ld0=np.linalg.slogdet(K)[1]
    def cov(T,x):
        X=x@x.T; d=x.shape[1]; k=len(x)
        C=np.einsum('ij,ab->iajb',T.d1(X),np.eye(d))+np.einsum('ij,ja,ib->iajb',T.d2(X),x,x)
        return C.reshape(k*d,k*d)
    def quad(T,x,G): g=G.ravel(); return g@np.linalg.solve(T.cov(x),g)
    def F(T,ys,rho=None):
        """ys: list of coordinates of u on e_0.. ; one point, or two with <u_perp,u'_perp>=rho*residual"""
        m=T.m; k=len(ys); P=T.n; mu=T.p*(T.E-T.r*m**T.p)+m*T.p*T.r*m**(T.p-1); dS=T.p*T.r*m**(T.p-1)
        R=[1-m*m-y@y for y in ys]
        if min(R)<=1e-9: return -1e3*(1-min(R))
        us=np.zeros((k,1+P+k)); us[:,0]=m; us[:,1:1+P]=ys
        us[0,1+P]=np.sqrt(R[0])
        if k==2: us[1,1+P]=rho*np.sqrt(R[1]); us[1,2+P]=np.sqrt(R[1]*(1-rho**2))
        pad=np.zeros((P,k)); x=np.vstack([np.hstack([T.xs,pad]),us]); gu=mu*us; gu[:,0]-=dS
        G=np.vstack([np.hstack([T.G,pad]),gu]); B=T.d2(1.)
        ld=np.linalg.slogdet(T.d1(x@x.T))[1]-T.ld0; vol=.5*sum(np.log(R))+(.5*np.log(1-rho**2) if k==2 else 0)
        return vol+k*(.5*np.log(np.e*B)+Phi(mu/np.sqrt(B)))-.5*ld-.5*(T.quad(x,G)-T.Q0)
    def sup(T,starts=4,seed=0):
        rg=np.random.default_rng(seed); best=(-9,None)
        for i in range(starts):
            y0=np.zeros(T.n) if i==0 else rg.normal(size=T.n)*.4*np.sqrt((1-T.m**2)/T.n)
            o=minimize(lambda y:-T.F([y]),y0,method='BFGS',options=dict(gtol=1e-8))
            if -o.fun>best[0]: best=(-o.fun,o.x)
        return best
    def next_row(T,y): return np.linalg.solve(T.L.T,y)
    def pair(T,y,starts=5,seed=1):
        "sup of the two-point exponent over both positions and residual overlap; compare with twice the one-point sup"
        P=T.n; rg=np.random.default_rng(seed); best=(-9,None)
        f=lambda z:-T.F([z[:P],z[P:2*P]],np.tanh(z[-1]))
        for i in range(starts):
            z0=np.concatenate([y,y,[[0,.3,-.3,.8,1.3][i%5]]])+(.02*rg.normal(size=2*P+1) if i>2 else 0)
            o=minimize(f,z0,method='BFGS',options=dict(gtol=1e-7))
            if -o.fun>best[0]: best=(-o.fun,o.x)
        return best
def tower(p,r,m,E,n,pair_at=()):
    rows=[]; out=[]
    for k in range(n+1):
        T=Tower(p,r,m,E,rows); v,y=T.sup(starts=3)
        q=m*m+y@y; e=None
        if k in pair_at: w,z=T.pair(y); e=(w-2*v,np.tanh(z[-1]))
        out.append((k,v,q,e)); rows=rows+[T.next_row(y)]
    return out
if __name__=='__main__':
    import sys
    from replica import quenched
    m,E=map(float,sys.argv[1:3]); n=int(sys.argv[3]); r=quenched(m,3,1.5,E); lines=['m=%.2f E=%.2f replica (q,value)=%s'%(m,E,[(round(float(a),4),round(float(b),6)) for a,b in r])]
    for k,v,q,e in tower(3,1.5,m,E,n,(0,1,2,3,5,8)): lines.append('  step %d bound %.6f q %.4f'%(k,v,q)+('' if e is None else '  pair excess %.6f at residual overlap %.3f'%e))
    print('\n'.join(lines))
