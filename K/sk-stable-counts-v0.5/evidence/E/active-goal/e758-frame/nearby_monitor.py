from screen import full,P,signal,np
from scipy.special import logsumexp
for q,t in [(.69,.99),(.72,.98)]:
    a=-.12;full.a=a;full.t=t
    n=256;p,u=full.law(n,True);f=np.array([(1+q)/2,(1-q)/2]);d,g,*h=np.loadtxt(P/f'potential-{q}-256.txt');h=np.array(h)
    z=d*(u[:,None]+u)/2+g*u[:,None]*u;L=h[:,None]+h+np.log(p[:,None]*p)
    mat=np.array([np.exp(L+sg*z-logsumexp(L+sg*z)) for sg in [1,-1]])
    eps=1e-7;rem=p-(1-eps)*(f[0]*mat[0].sum(1)+f[1]*mat[1].sum(1));mat=(1-eps)*mat+rem[:,None]*rem/eps
    signed=f[0]*mat[0]-f[1]*mat[1];A=np.sum(signed*(u[:,None]+u)/2);C=np.sum(signed*(u[:,None]*u))
    print('parameters',q,t)
    signal(q,u,p,mat,A,C,'nearby',a,t)
