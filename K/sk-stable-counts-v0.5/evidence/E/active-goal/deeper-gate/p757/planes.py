"""Entropy supporting planes for joint signed mean A and covariance C."""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, logsumexp
from scipy.optimize import minimize

m=1.514; e=.757; v=.55089;a=-.13848
p0=np.array([.240652121157966,-.124987897809,.08322,-.01485])
def data(n):
    b=.0527;L=8.5
    xx,ww=roots_legendre(n)
    x=b+(1+xx)*(L-b)/2
    lw=np.log(ww*(L-b)/2)-.5*np.log(2*np.pi)-(x-e)**2/2
    T=(x-m)/.7
    V=np.array([T,T**2,T**3,T**4])
    lp=lw+p0@V
    lp-=logsumexp(lp)
    direct=V@np.exp(lp)
    W=V-direct[:,None]
    U=(x-m)/np.sqrt(v)
    F=np.concatenate([W[:,None,:]+W[:,:,None],((U[:,None]+U)/2)[None,:,:],(U[:,None]*U)[None,:,:]]).reshape(6,-1)
    return (lp[:,None]+lp).flatten(),F
def calc(t,q,env,AC=False):
    l,F=env
    fr=np.array([(1+q)/2,(1-q)/2])
    pos=t[:4]@F[:4];sig=t[4:]@F[4:]
    lp=logsumexp(l+pos+sig);lm=logsumexp(l+pos-sig)
    if AC:
        pp=fr[0]*np.exp(l+pos+sig-lp);pm=fr[1]*np.exp(l+pos-sig-lm)
        return fr@[lp,lm],np.r_[F[:4]@(pp+pm),F[4:]@(pp-pm)]
    return np.array([lp,lm])
def plane(q,A,C,t0,env):
    def fg(t):
        k,M=calc(t,q,env,True)
        return k-t[4]*A-t[5]*C,M-np.array([0,0,0,0,A,C])
    r=minimize(fg,t0,jac=True,method='L-BFGS-B',bounds=[(-180,180),(-120,120),(-8,8),(-10,.035),(-250,250),(-160,160)],options={'maxiter':100,'ftol':1e-14,'gtol':2e-8})
    return r.x,calc(r.x,q,env)
def F(q,A,C):
    fr=np.array([(1+q)/2,(1-q)/2]);Q=1-q*q
    u=A*A/Q;B=C+q*u;mu=m*u+2*np.sqrt(v)*A*(B-q)/Q; S=(1-u)**2+B*B
    G=a*a/2-(mu-a)**2/(2*np.maximum(S,1e-200))
    return -fr@np.log(fr)-np.log(2)-.5*np.log(Q)+(-v*q*q+m*np.sqrt(v)*q*A+v*q*C)/Q+v*(1+q*q)*A*A/(2*Q**2)+G
def main():
    import sys
    q=float(sys.argv[1]);fr=np.array([(1+q)/2,(1-q)/2]);K=41
    x,y=np.meshgrid(np.linspace(-1,1,751),np.linspace(-1,1,751),indexing='ij')
    A=x*np.sqrt(1-q*q);C=y
    if q<=.165:
        rr=np.sqrt(v); K=1-v/2-a*m+a*a; H=(1-a*a)/2; B=-a*rr
        det=K*H-B*B
        lin=np.array([(H*rr*(m-2*a)-B*v)/(2*det),
                     (K*v-B*rr*(m-2*a))/(2*det)])
        ap,cp=np.meshgrid(q*(lin[0]+np.linspace(-.50,.50,181)),q*(lin[1]+np.linspace(-.50,.50,181)))
        A=np.r_[A.ravel(),ap.ravel()];C=np.r_[C.ravel(),cp.ravel()]
        x=A/np.sqrt(1-q*q)
        y=C
    vmask=(np.abs(C+q*x*x)<=1-x*x)&(A<=(m-.0527)*(1-q)/np.sqrt(v))&(A>=-(m-.0527)*(1+q)/np.sqrt(v))
    F0=F(q,A,C)
    val=F0.copy();val[~vmask]=-np.inf
    env=data(68);env2=data(91)
    bank=[];par=np.zeros(6)
    for i in range(800):
        idx=np.unravel_index(val.argmax(),val.shape)
        top=val[idx];a0=A[idx];c0=C[idx]
        if i%25==0:print(i,top,a0,c0,flush=True)
        if top<-min(.000054,.0007*q*q):break
        if bank:
            d=[(old[0]-a0)**2+(old[1]-c0)**2 for old in bank];par=bank[np.argmin(d)][2]
        tt,bb=plane(q,a0,c0,par,env)
        bb2=calc(tt,q,env2)
        bb=np.maximum(bb,bb2)
        bank.append((a0,c0,tt,bb))
        before=val[idx];val=np.minimum(val,F0-tt[4]*A-tt[5]*C+fr@bb)
        if before-val[idx]<2e-10:
            print('stalled',idx,top,tt,bb,bb2,flush=True);break
    print('bank',len(bank),'top',val.max(),flush=True)
    out=np.array([[aa,cc,*t,*b] for aa,cc,t,b in bank])
    np.savetxt(Path(__file__).parent/f'planes-{q}.txt',out,fmt='%.14g')
if __name__=='__main__':main()
