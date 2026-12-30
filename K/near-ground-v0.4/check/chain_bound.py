"""Checks for Section 3 (upper bound).

Usage: python3 chain_bound.py
(1) Covariances of the linear functional of Section 3 on explicit finite vectors, against the closed forms.
(2) The bound given by the discretised chain of the proof, minus S(E), for growing numbers of steps.
Floating point, not certified.
"""
import numpy as np
from branch_scan import Mix,branch,mpf
rng=np.random.default_rng(1)
def fns(c):
    P=np.array(list(c));V=np.array(list(c.values()),float);V/=V.sum()
    return (lambda t:float((V/P)@(t**P.astype(float))),lambda t:float(V@t**(P-1.)),lambda t:float((V*(P-1))@t**(P-2.)))
def gausscheck(c,n):
    xi,x1,x2=fns(c); N=n+3
    t=np.r_[0,np.sort(rng.random(n-1)),1.]; d=np.diff(t); m=np.sort(rng.random(n));m[-1]=1;beta=rng.random()*2+.2
    G=np.zeros(n+1);G[n]=rng.random()*.6+.1
    for j in range(n,0,-1):G[j-1]=G[j]+beta*m[j-1]*d[j-1]
    O=np.linalg.qr(rng.normal(size=(N,N)))[0]; e=[O[:,j]*np.sqrt(d[j]*N) for j in range(n)]; z=np.cumsum([0*e[0]]+e,axis=0)
    # observables: linear forms (a_j coefficient of H(z_j), v_j vector for grad)
    def cov(A,Bv):
        s=0
        for i in range(n+1):
            for j in range(n+1):
                R=z[i]@z[j]/N;a,v=A[0][i],A[1][i];b,w=Bv[0][j],Bv[1][j]
                s+=a*b*N*xi(R)+x1(R)*(b*(v@z[j])+a*(w@z[i])+v@w)+x2(R)*(v@z[j])*(w@z[i])/N
        return s
    la=np.zeros(n+1);lv=np.zeros((n+1,N))
    for j in range(1,n+1):
        la[j]+=beta*m[j-1];la[j-1]-=beta*m[j-1];lv[j]+=G[j]*e[j-1]/d[j-1];lv[j-1]-=G[j-1]*e[j-1]/d[j-1]
    Lam=(la,lv);yv=np.zeros((n+1,N));yv[n]=z[n]/N;Y=(np.zeros(n+1),yv)
    a=[x1(s) for s in t]
    w=[(a[j]-a[j-1])*G[j-1]*G[j]/d[j-1] for j in range(1,n+1)]
    integ=0
    for j in range(1,n+1):
        s,W=np.polynomial.legendre.leggauss(40);u=t[j-1]+(s+1)/2*d[j-1];integ+=m[j-1]*sum(W*d[j-1]/2*np.array([x2(q)*(G[j]+beta*m[j-1]*(t[j]-q)) for q in u]))
    V=sum(x2(t[j])*G[j]**2 for j in range(1,n+1))+beta*integ+sum(w)
    yh=beta+G[n]*(1+x2(1))-sum(beta*(m[j]-m[j-1])*a[j]*t[j] for j in range(1,n))
    # F rows
    Fs=[]
    for j in range(1,n+1):
        Qm=np.linalg.svd(np.array(z[j:]))[2][n-j+1:]
        for v in Qm: q=np.zeros((n+1,N));q[j]=v;Fs.append((np.zeros(n+1),q))
    KF=np.array([[cov(p,q) for q in Fs] for p in Fs]); yF=max(abs(cov(Y,p)) for p in Fs)
    return abs(cov(Lam,Lam)/N-V),abs(cov(Y,Lam)-yh),yF,np.linalg.eigvalsh(KF)[0]
gx,gw=np.polynomial.legendre.leggauss(24)
def proofchain(c,frac,k):
    m=Mix(c);b=branch(m);q=b['pt'](mpf(frac));xi,x1,x2=fns(c);tc,L,be,E=[float(q[x]) for x in('tc','L','b','E')]
    t=np.r_[np.arange(k+1)*tc/k,1.];G=np.r_[[x2(s)**-.5 for s in t[:-1]],L];d=np.diff(t);mm=(G[:-1]-G[1:])/be/d
    Q=0;r=0;a=[x1(s) for s in t]
    for j in range(1,k+2):
        u=t[j-1]+(gx+1)/2*d[j-1];Gm=G[j]+be*mm[j-1]*(t[j]-u);Q+=d[j-1]/4*np.sum(gw*(np.array([x2(s) for s in u])*Gm+1/Gm))
        w=(a[j]-a[j-1])*G[j-1]*G[j]/d[j-1];r+=(w-1-np.log(w))/mm[j-1]
    B=x2(1.);yh=be+L*(1+B)-sum(be*(mm[j]-mm[j-1])*a[j]*t[j] for j in range(1,k+1))
    return be*(Q-E)+r/2+max(0,2*np.sqrt(B)-yh)**2/(2*(B-1))-float(q['S'])
if __name__=='__main__':
    w=[0,0,0,9]
    for c in ({3:1.},{2:.35,5:.1,9:.55},{2:.4,5:.6},{3:.5,4:.5}):
        for n in (1,2,3,4,6):
            r=gausscheck(c,n); w=[max(w[0],r[0]),max(w[1],r[1]),max(w[2],r[2]),min(w[3],r[3])]
    print('covariance errors %.1e %.1e %.1e, smallest eigenvalue %.1e'%tuple(w)); assert max(w[:3])<1e-9 and w[3]>0
    for c in ({2:.35,5:.1,9:.55},{2:.4,5:.6}):
        e=[proofchain(c,'.5',k) for k in (1,4,16,64)]
        print('chain bound minus S',c,['%.2e'%x for x in e]); assert e[0]>e[1]>e[2]>e[3]>-1e-12 and e[3]<2e-8
    print('OK')
