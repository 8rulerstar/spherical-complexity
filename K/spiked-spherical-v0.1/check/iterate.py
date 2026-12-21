"""p=3. The linear iteration x_{j+1}=mv+al Z(A1)+(1-q)Z(A2), d_{j+1}=-(S'v+Z(A1))/kappa from x_0=mv, d_0=-S'v/kappa.
All data of all steps are revealed. Frame: v, zeta_0, zeta_1,...; tensors n_i orthonormal in Sym^2(span of earlier frame vectors), Z(A)=sqrt3 sum <n_i,A> zeta_i.
'frame' : exponent F_k(y) given ALL data, value and gradient at x_k compared with the replica value, chain formula, random search.
'sim'   : a real symmetric Gaussian tensor, size N, compared with the predicted gradient and Hessian product."""
import sys,numpy as np
from scipy.optimize import minimize,brentq
P=3
def star(m,r,E):
    S,S1=r*m**3,3*r*m*m; mu=3*(E-S)+m*S1; q=m*m; t=-r*m**3
    for _ in range(4000):
        ka=3-3*q*q; th=(1-q)*(mu-(6-6*q)*t)/(9-9*q*q); al=3*th; t=-(S1*m+al*3*q*q+(1-q)*6*q*t)/ka; D=(S1**2+3*q*q)/ka**2
        q=m*m+al**2*3*q*q+2*al*(1-q)*6*q*t+(1-q)**2*(6*t*t+6*q*D)
    return S,S1,mu,q,t,D,ka,al
def psihat(m,r,E):
    S,S1,mu,q,t1,D1,ka,al=star(m,r,E); th=al/3; h=th/(1-q); t=t1+h*q; T=t+th; de=-S1/ka+h*m; D=D1+2*h*t1+h*h*q; c=1/ka-th*th/(1-q); Pp=D-c
    R=np.array([[1-q,th],[th,Pp-D]]); N0=np.array([[q-m*m,t-m*de],[t-m*de,D-de*de]])
    return .5*np.log(abs(np.linalg.det(R)))+.5*np.trace(np.linalg.solve(R,N0))+.5*(3*Pp+6*T*T)-.5*(3*q*q*D+6*q*t*t)+S1*de-mu*T+.5*np.log(6)+1-.5*np.log(np.e*2)+E*E/2
def run(m,r,E,k):
    S,S1,mu,q,t,D,ka,al=star(m,r,E); n=2*k+4; e=np.eye(n); ns=[]
    def add(A):
        B=A.copy()
        for _ in range(3): B-=sum((np.sum(B*M)*M for M in ns),np.zeros_like(B))
        if np.linalg.norm(B)>1e-13*max(np.linalg.norm(A),1e-300) and np.linalg.norm(B)>1e-17: ns.append(B/np.linalg.norm(B))
    Z=lambda A: np.sqrt(3)*sum(np.sum(M*A)*e[i+1] for i,M in enumerate(ns))
    x=m*e[0]; d=-S1/ka*e[0]; xs=[(x,d)]; add(np.outer(e[0],e[0]))
    for j in range(k):
        A1,A2=np.outer(x,x),np.outer(x,d)+np.outer(d,x); add(A2); add(A1)
        z,z1=Z(A1),Z(A2); x,d=m*e[0]+al*z+(1-q)*z1,-(S1*e[0]+z)/ka; xs.append((x,d))
    return ns,xs,(S,S1,mu,q,t,D,ka,al)
def Fhat(y,ns,m,S1,mu,E):
    # u = m v + y + w e_last ; gradient on span(frame, w)
    L=len(ns)+1; u=np.r_[m,y,0.]; r=1-u@u
    if r<1e-10: return -50.
    u[-1]=np.sqrt(r); n=len(u); I=np.eye(n); NN=[np.pad(M[:L,:L],(0,n-L)) for M in ns]; f=np.outer(u,u)
    tens=lambda M: (np.einsum('ij,kl->klij',M,I)+np.einsum('ik,jl->klij',M,I)+np.einsum('jk,il->klij',M,I)) # placeholder index order fixed below
    def rows(M): # e_l -> sym(M x e_l)
        return np.array([((np.einsum('ij,k',M,b)+np.einsum('ik,j',M,b)+np.einsum('jk,i',M,b))/3).ravel() for b in I])
    H=np.vstack([rows(M) for M in NN]); Us,s,Vt=np.linalg.svd(H,full_matrices=False); Q=Vt[s>1e-8]
    J=np.sqrt(3)*sum(rows(M)[i+1] for i,M in enumerate(NN)); B=3*rows(f); g=mu*u-S1*I[0]-B@J; Bq=B@Q.T; C=B@B.T-Bq@Bq.T
    kap=1-sum(np.sum(M*f)**2 for M in NN); val=.5*np.log(r/kap)-.5*g@np.linalg.solve(C,g)+E*E/2
    return val if np.isfinite(val) else -50.
if __name__=='__main__' and sys.argv[1]=='frame':
    m,r,E=map(float,sys.argv[2:5]); ps=psihat(m,r,E); rg=np.random.default_rng(1)
    for k in (1,2,3):
        ns,xs,(S,S1,mu,q,t,D,ka,al)=run(m,r,E,k); L=len(ns)+1; x=xs[k-1][0]; f=lambda y:Fhat(y,ns,m,S1,mu,E); y0=x[1:L]
        g=np.array([(f(y0+1e-5*b)-f(y0-1e-5*b))/2e-5 for b in np.eye(L-1)]); best=-9
        for i in range(10):
            y=rg.normal(size=L-1); y*=rg.uniform(0,.95)*np.sqrt(1-m*m)/np.linalg.norm(y)
            if i<4: y=np.r_[y[0],y[1:]*.2]
            o=minimize(lambda y:-f(y),y,method='BFGS',options=dict(maxiter=60)); best=max(best,-o.fun)
        print(f'm={m} r={r} E={E} k={k} data={len(ns)} Psi={ps:.10f} F(x_k)-Psi={f(y0)-ps:.2e} |grad|={np.abs(g).max():.1e} max found-Psi={best-ps:.2e}',flush=True)
if __name__=='__main__' and sys.argv[1]=='sim':
    N=int(sys.argv[2]); m,r,E=map(float,sys.argv[3:6]); S,S1,mu,q,t,D,ka,al=star(m,r,E); rg=np.random.default_rng(int(sys.argv[6]))
    G=rg.normal(size=(N,N,N)).astype(np.float64)/np.sqrt(N); G=(G+G.transpose(1,2,0)+G.transpose(2,0,1)); G=(G+G.transpose(1,0,2))/6
    con=lambda a,b: (G@a)@b
    v=rg.normal(size=N); v/=np.linalg.norm(v); x_=m*v; d_=-S1/ka*v; Ax=x_*0; x,d=x_,d_; xp=dp=None
    # noise part = data minus Onsager term 6<x_j, [al A1+(1-q)A2](x_{j-1})(e)>+..., computed from the coefficients of x_j,d_j
    for j in range(5):
        g,h=3*con(x,x),6*con(x,d)
        if j==0: on=on2=0
        else:
            X=lambda a:xp*(xp@a); Y=lambda a:xp*(dp@a)+dp*(xp@a)
            cx=lambda a: al*X(a)+(1-q)*Y(a); cd=lambda a:-X(a)/ka
            on=6*cx(x); on2=6*(cx(d)+cd(x))
        z,z1=g-on,h-on2; print(f'N={N} step {j}: |x|^2/q={x@x/q:.4f} |Z|^2/xi\'={z@z/(3*(x@x)**2):.4f} <Z,v>/|Z|={z@v/np.linalg.norm(z):.3f} |Z\'|^2 ratio={z1@z1/(6*((x@x)*(d@d)+(x@d)**2)):.4f}',end=' ')
        xp,dp=x,d; x,d=m*v+al*z+(1-q)*z1,-(S1*v+z)/ka; print(f'step change {np.linalg.norm(x-xp)/np.linalg.norm(xp):.1e}',flush=True)
