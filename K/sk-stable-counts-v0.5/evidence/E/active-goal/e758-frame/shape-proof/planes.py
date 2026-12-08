"""Entropy supporting planes for joint signed mean A and covariance C."""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, logsumexp
from scipy.optimize import minimize

import json
cfg=json.loads((Path(__file__).parent/'law.json').read_text())
e=float(cfg['e']);m=2*e;v=float(cfg['variance']);a=float(cfg['a']);b=float(cfg['b']);L=float(cfg['L'])
p0=np.array([float(cfg['lcenter'])]+list(map(float,cfg['coeffs'])))
degree=int(cfg['moments'])
def data(n):
    xx,ww=roots_legendre(n);x=b+(1+xx)*(L-b)/2
    lw=np.log(ww*(L-b)/2)-.5*np.log(2*np.pi)-(x-e)**2/2
    z=(x-m)/.7;V=np.array([z**i for i in range(degree+1)])
    lp=lw+p0@V[1:len(p0)+1];lp-=logsumexp(lp)
    _,R=np.linalg.qr(np.sqrt(np.exp(lp))[:,None]*V.T)
    transform=np.linalg.inv(R.T);basis=transform[1:]@V
    W=basis-(basis@np.exp(lp))[:,None];u=(x-m)/np.sqrt(v)
    F=np.concatenate([W[:,None,:]+W[:,:,None],((u[:,None]+u)/2)[None,:,:],(u[:,None]*u)[None,:,:]]).reshape(degree+2,-1)
    return (lp[:,None]+lp).flatten(),F,transform
def calc(t,q,env,AC=False):
    l,F,_=env;fr=np.array([(1+q)/2,(1-q)/2])
    pos=t[:-2]@F[:-2];sig=t[-2:]@F[-2:]
    lp=logsumexp(l+pos+sig);lm=logsumexp(l+pos-sig)
    if AC:
        pp=fr[0]*np.exp(l+pos+sig-lp);pm=fr[1]*np.exp(l+pos-sig-lm)
        return fr@[lp,lm],np.r_[F[:-2]@(pp+pm),F[-2:]@(pp-pm)]
    return np.array([lp,lm])
def plane(q,A,C,t0,env):
    def fg(t):
        k,M=calc(t,q,env,True)
        return k-t[-2]*A-t[-1]*C,M-np.r_[np.zeros(degree),A,C]
    r=minimize(fg,t0,jac=True,method='L-BFGS-B',bounds=[(-100,100)]*degree+[(-400,400),(-400,400)],options={'maxiter':120,'ftol':1e-14,'gtol':2e-8})
    return r.x,calc(r.x,q,env)
def raw(t,env):
    return np.r_[(t[:-2]@env[2][1:])[1:],t[-2:]]
tau=float(cfg['tau'])
trials=np.loadtxt(Path(__file__).parent/'gaussian-trials.txt')
def F(q,A,C):
    f=np.array([(1+q)/2,(1-q)/2]);Q=1-q*q;r=np.sqrt(v)
    b0=-f@np.log(f)-np.log(2)-.5*np.log(Q)+(-v*q*q+m*r*q*A+v*q*C)/Q+v*(1+q*q)*A*A/(2*Q**2)
    eta=np.interp(q,trials[:,0],trials[:,1])
    def at_eta(eta):
        c=0.;b=-2*a;shift=-2*eta*(v+a*a+tau)+a*a/2+tau-1-np.log(tau)
        for sg in (1,-1):
            den=1+sg*q;D=sg*r*A/den;R=1+sg*C-A*A/den;diag=A*A/den*(m+D)+2*D*R
            Bsq=(sg*m*A+r*(1+sg*C))**2/den;W=1-4*eta*R;dd=2*eta*D*R
            c+=R*R/W;b+=diag+2*R*dd/W
            shift+=eta*(Bsq+D*D*R)-np.log(np.maximum(1e-20,1-2*eta*R))/2+dd*dd/W
        return shift-b*b/(4*np.maximum(c,1e-20))
    return b0+np.minimum(at_eta(eta),at_eta(0.))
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
    vmask=(np.abs(C+q*x*x)<=1-x*x)&(A<=(m-b)*(1-q)/np.sqrt(v))&(A>=-(m-b)*(1+q)/np.sqrt(v))
    for k,call in np.loadtxt(Path(__file__).parent/'clipped.txt'):
        f=(1-q)/2
        vmask&=(A >= -2*.7/np.sqrt(v)*(k*f+call)) & (A <= 2*.7/np.sqrt(v)*(-k*f+call+k))
    F0=F(q,A,C)
    val=F0.copy();val[~vmask]=-np.inf
    env=data(68);env2=data(91)
    bank=[];par=np.zeros(degree+2)
    for i in range(800):
        idx=np.unravel_index(val.argmax(),val.shape)
        top=val[idx];a0=A[idx];c0=C[idx]
        if i%25==0:print(i,top,a0,c0,flush=True)
        if top<-min(.000010,.00016*q*q):break
        if bank:
            d=[(old[0]-a0)**2+(old[1]-c0)**2 for old in bank];par=bank[np.argmin(d)][2]
        tt,bb=plane(q,a0,c0,par,env)
        bb2=bb.copy()
        bb=np.maximum(bb,bb2)
        bank.append((a0,c0,tt,bb))
        before=val[idx];val=np.minimum(val,F0-tt[-2]*A-tt[-1]*C+fr@bb)
        if before-val[idx]<2e-10:
            print('stalled',idx,top,tt,bb,bb2,flush=True);break
    print('bank',len(bank),'top',val.max(),flush=True)
    out=np.array([[aa,cc,*raw(t,env),*b] for aa,cc,t,b in bank])
    np.savetxt(Path(__file__).parent/f'planes-{q}.txt',out,fmt='%.14g')
if __name__=='__main__':main()
