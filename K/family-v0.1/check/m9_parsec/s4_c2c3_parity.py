# check 4 (task 3): do (C2) and the pair exponent of (C3) see the parity of b?  Definition (2.1)/(K) of [E], generic in b.
# Ltwo(c) from the 12x12 covariance of the triple, and the pair exponent T(E,y,k,h,l,0) at k=p+kappa*eps, for b=640,641,642 at the same eps.
from lib9 import *
mp.dps=40
def K_gen(d,pts,vals,mus):
    n=len(pts); dim=len(pts[0])
    dot=lambda A,B: sum(x*y for x,y in zip(A,B))
    F=[];dd=[]
    for x,vv,mu in zip(pts,vals,mus):
        F.append((1,[0]*dim,x)); dd.append(vv)
        for i in range(dim):
            w=[0]*dim; w[i]=1; F.append((0,w,x)); dd.append(mu*x[i])
    m=len(F); S=matrix(m,m)
    for i in range(m):
        for j in range(m):
            c,w,x=F[i]; c2,w2,y=F[j]; q=dot(x,y)
            S[i,j]=c*c2*d.xi(q)+c*d.xi1(q)*dot(w2,x)+c2*d.xi1(q)*dot(w,y)+d.xi1(q)*dot(w,w2)+d.xi2(q)*dot(w,y)*dot(w2,x)
    dv=matrix(dd); Q=(dv.T*lu_solve(S,dv))[0]
    G=matrix(n,n);A=matrix(n,n)
    for i in range(n):
        for j in range(n): G[i,j]=dot(pts[i],pts[j]); A[i,j]=d.xi1(G[i,j])
    th=sum(theta(d.xi2(dot(x,x)),mu) for x,mu in zip(pts,mus))
    return mpf(n)/2+th+log(mp.det(G))/2-log(mp.det(A))/2-Q/2
def L2(d,c):
    p=d.p; e=1-p; y=1/d.m+d.B*d.m
    ph=mp.acos(c)/2
    z=[sqrt(p),0,0]; t1=[sqrt(p),sqrt(e)*mp.cos(ph),sqrt(e)*mp.sin(ph)]; t2=[sqrt(p),sqrt(e)*mp.cos(ph),-sqrt(e)*mp.sin(ph)]
    K3=K_gen(d,[z,t1,t2],[d.h,d.E,d.E],[d.lam,y,y])
    K2=K_gen(d,[[sqrt(p),0],[sqrt(p),sqrt(e)]],[d.h,d.E],[d.lam,y])
    return K3-2*K2+cval(d), K2
def Tpair(d,kap):
    p=d.p; e=1-p; y=1/d.m+d.B*d.m; k=p+kap*e
    z=[k,sqrt(p-k*k)]; tau=[mpf(1),mpf(0)]
    return K_gen(d,[z,tau],[d.h,d.E],[d.lam,y])     # z critical on S_p (rho'=0), reference data
for a,rho,b0_,epsb in [(4,'0.5',640,'0.014'),(3,'0.5',2560,'0.008'),(6,'0.3',1280,'0.005')]:
    rows=[]
    for b in (b0_,b0_+1,b0_+2):
        d=Data(a,rho,b,1-mpf(epsb))
        r=[d.T,d.n]
        l2=[L2(d,mpf(c))[0] for c in ('-0.9','-0.5','0','0.3','0.7','0.95')]
        k2=L2(d,mpf(0))[1]
        tp=[Tpair(d,mpf(kp))-d.T for kp in ('-0.2','0.1','0.2')]
        rows.append([d.T,d.n,k2-d.T]+l2+tp)
    print(f"a={a} rho={rho} eps={epsb}: T,n at b={b0_}: {float(rows[0][0]):.5f} {float(rows[0][1]):.4f};  T(E,y,p,h,l,0)-T at the three b: {[float(r[2]) for r in rows]}")
    names=['T','n','K2-T']+['L2(c=%s)'%c for c in ('-0.9','-0.5','0','0.3','0.7','0.95')]+['Tpair-T(kap=%s)'%k for k in ('-0.2','0.1','0.2')]
    for j,nm in enumerate(names):
        if j==2: continue
        e_,o_,e2=rows[0][j],rows[1][j],rows[2][j]
        dev=o_-(e_+e2)/2; step=(e2-e_)/2
        print(f"   {nm:18s} even {float(e_): .6e}  odd {float(o_): .6e}  even {float(e2): .6e} | odd-mean(even) {float(dev): .1e}  half step {float(step): .1e}")
