from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, logsumexp
import sys
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'e758-middle'))
import full
def signal(q,u,p,prob,A,C,method,a=-.125739,tau=.99):
    e=.758;v=.544702;r=np.sqrt(v);m=2*e
    s=np.array([1.,-1.]);f=(1+s*q)/2
    alpha=s*A/np.sqrt(1+s*q); beta=r/np.sqrt(1+s*q)
    R=1+s*C-alpha**2;D=alpha*beta;M=m+D;B=alpha*M+beta*R
    d=alpha**2*M+2*D*R
    if method in ('fixed','nearby'):
        ellm,Vm=(-.0033,1.) if method=='fixed' else ((-.05254,1.) if q==.69 else (-.04265,.99736))
        ell=np.array([(2*a-sum(d)-R[1]*ellm)/R[0],ellm])
        L=D+ell
        Vp=(2*(v+a*a+tau)-np.sum(B**2+R*L**2)-R[1]*Vm)/R[0];V=np.array([Vp,Vm])
    else:
        G,grad,eta,lam=full.pair.gate(q,A,C,m,v,a,tau)
        ell=2*R*(lam+2*eta*D)/(1-4*eta*R);L=D+ell;V=1/(1-2*eta*R)
    gam=R@V/(2*tau)
    offset=((B-alpha*L)/np.sqrt(1+s*q)-r)/np.sqrt(tau)
    us=(L.mean()-a)/np.sqrt(tau);joint=s*(L[0]-L[1])/(2*np.sqrt(tau))
    Z=offset[:,None,None]+us*u[None,:,None]+joint[:,None,None]*u[None,None,:]
    v0=sum(fi*(wt*z).sum(axis=1) for fi,wt,z in zip(f,prob,Z))/p
    from math import factorial
    h0=np.ones_like(Z);h1=Z.copy()
    for k in range(1,9):
        cond=sum(fi*(wt*hobs).sum(axis=1) for fi,wt,hobs in zip(f,prob,h1))/p
        score=p@(cond*cond)/(2*factorial(k))
        print('conditional Hermite',k,'squared normalized drift',score)
        h0,h1=h1,Z*h1+k*(gam-1)*h0
    # Conditional row mean and conditional second Hermite.
    k2=sum(fi*(wt*(z*z+gam-1)).sum(axis=1) for fi,wt,z in zip(f,prob,Z))/p
    val=p@(v0*v0)/(2*gam)
    # For paired tests Z_1 F(U) + Z_2 F(V), project the test off both spin and field directions.
    def bound(F):
        dF=p@(F*v0)
        norm=[]
        for ti in [1,-1]:
            mat=F[:,None]+ti*s[:,None,None]*F[None,None,:]
            Uhat=(1+ti*s)/np.sqrt(2*(1+ti*q));What=(u[:,None]+ti*s[:,None,None]*u[None,None,:])/np.sqrt(2)
            FL=np.array([np.sum(wt*mi) for wt,mi in zip(prob,mat)])
            FW=np.array([np.sum(wt*mi*wi) for wt,mi,wi in zip(prob,mat,What)])
            nu=f@np.array([np.sum(wt*mi*mi) for wt,mi in zip(prob,mat)])
            i=(1-ti)//2
            dot1=f@(FL*Uhat);dot2=(f@FW-alpha[i]*dot1)/np.sqrt(R[i])
            norm.append(nu-dot1**2-dot2**2)
        var=np.sum(R*V*norm)/(2*tau)
        return (2*dF)**2/(2*var),var
    zeta,hvar=bound(v0)
    cov=np.zeros((len(p),len(p)));Dg=np.diag(p);sd=f[0]*prob[0]-f[1]*prob[1]
    for i,tg in enumerate((1,-1)):
        ct=(1+tg*s)/np.sqrt(2*(1+tg*q))
        ku=2*sum(fi*cp*pk.sum(1) for fi,cp,pk in zip(f,ct,prob))
        kw=np.sqrt(2)*(p*u+tg*(sd@u))
        kz=(kw-alpha[i]*ku)/np.sqrt(R[i])
        cov+=R[i]*V[i]/(2*tau)*(2*(Dg+tg*sd)-np.outer(ku,ku)-np.outer(kz,kz))
    mu2=2*p*v0
    inv=np.linalg.pinv(cov,hermitian=True,rcond=1e-10)
    opt=mu2@inv@mu2/2
    Fopt=inv@mu2
    if method=='fixed':
        np.savetxt(P/'monitor-512.txt',Fopt,fmt='%.14g')
        print('trial range',Fopt.min(),Fopt.max())
    if method=='nearby':np.savetxt(P/f'monitor-{q}-256.txt',Fopt,fmt='%.14g')
    print('best common signed linear projection cost',opt,'direct',bound(Fopt)[0],flush=True)

    print(method,'A,C,gamma',A,C,gam,'L2(mean)',p@(v0*v0),'one cost',val,'both',zeta,'conditional second L2',p@(k2*k2), 'corr second mean-max',np.max(np.abs(k2)))
    tab=np.linspace(min(u),max(u),12)
    for i,(l,h) in enumerate(zip(tab,tab[1:])):
        mask=(u>=l)&(u<=(h+1e-10) if i==len(tab)-2 else u<h)
        if np.any(mask):
            print('bin',round(l,3),round(h,3),round(p[mask].sum(),5),round(p[mask]@v0[mask]/p[mask].sum(),5),round(p[mask]@k2[mask]/p[mask].sum(),5))
    return val,zeta
def raw():
    n=512;q=.97;p,u=full.law(n,True);f=np.array([(1+q)/2,(1-q)/2]);w,g,*h=np.loadtxt(P.parent/'e758-middle'/'potential-512.txt');h=np.array(h)
    k=w*(u[:,None]+u)/2+g*u[:,None]*u
    ll=[h[:,None]+h+np.log(p[:,None]*p)+t*k for t in [1,-1]]
    prob=np.array([np.exp(z-logsumexp(z)) for z in ll])
    eps=1e-7
    rem=p-(1-eps)*(f[0]*prob[0].sum(1)+f[1]*prob[1].sum(1))
    prob=(1-eps)*prob+rem[:,None]*rem/eps
    xx=(u[:,None]+u)/2;yy=u[:,None]*u
    sd=f[0]*prob[0]-f[1]*prob[1]
    return u,p,prob,np.sum(sd*xx),np.sum(sd*yy)
if __name__=='__main__':
    u,p,pp,A,C=raw();signal(.97,u,p,pp,A,C,'fixed')
    ex,A,C,eta,lam,d1,d2,p,pp,u,h,th=full.fit(.97,(.0504,.8614),96,False,True);signal(.97,u,p,pp,A,C,'optimized')
