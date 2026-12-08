"""Numerical reconnaissance for positive retained symmetric-pair excess at contact."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import csv, math
from time import perf_counter

D=np.longdouble
def contacts(p,u):
    lam=1/(1+u); v=u*lam; y=(1+lam)/2
    z=v*(1+u/p) if u>=p-3 else u*(2+u)*(p+(2*p-2)*u)/(p*(1+u)*(2+p*u))
    zm=z if u>=p-3 else 2*(np.sqrt(1+(p-1)*u)-y)/p
    return y,z,zm

def angular(q,p,u,z):
    x=q*q; w= -np.expm1(2*np.log(abs(q)))
    t=np.sign(q)**(p%2)*np.exp((p-2)*np.log(abs(q)))
    R=np.where(q>=0,-np.expm1((p-2)*np.log(abs(q))),1-t)/w
    lam=1/(1+u); v=u*lam
    t1=np.sign(q)**(p%2)
    qp=np.where(t1>0,1+x*t,-np.expm1(p*np.log(abs(q))))
    L=u*R*(2+u+u*t)*lam**2
    T=2/(1+x)+u*R+p*u*t/qp
    assert min(T)>0
    dw=v*(1/(1+x)-R)+p*(z-v)*t/qp
    tlog=x*L
    small=tlog<D("1e-4")
    kernel=np.empty_like(x)
    vals=tlog[small]
    kernel[small]=D(".5")+vals*(-D(1)/3+vals*(D(".25")+vals*(-D(".2")+vals/6)))
    vals=tlog[~small]
    kernel[~small]=(vals-np.log1p(vals))/(vals*vals)
    S=1/(1+x)-np.expm1((p-3)*np.log(x))/w
    return L*L*kernel/2-v*v*S/2+p/u*(z-v)**2*t/(x*qp)-dw*dw/(T*x)

def boundary(p):
    f=lambda u:.5*math.log1p(u)-(2*u+3*u*u+2*u**3/p)/(4*(1+u)**2)
    hi=4*p
    while f(hi)>0: hi*=2
    return brentq(f,p-3,hi)

def scan():
    result=[]
    for p in [*range(4,17),19,20,31,64,101,500,1001,10000,100001,1000000]:
        W=boundary(p)
        q=np.unique(np.r_[np.arange(1,992)/1000,np.exp(-np.geomspace(1e-4,1000,341)/p),1-np.geomspace(1e-5,.2,117)])
        q=q[(q>.002)&(q<1-5e-7)].astype(D)
        if p%2: q=np.r_[q,-q[q<.999]]
        us=np.unique(np.r_[np.geomspace(1e-4/p,W*.99999999,183),[W*k for k in (.05,.5,.999,.9999,.999999)],np.geomspace(.005,.99,57)*p])
        us=us[us<W]
        worst=(-float('inf'),)
        for u0 in us:
            u=D(float(u0))
            y,z,zm=contacts(p,u)
            for name,target in [('all',z),('max',zm)]:
                rate=angular(q,p,u,target)
                norm=rate/(u/(1+u))**2
                # High cancellation at the negative singular endpoint combined with a small u.
                if u < 1e-3:
                    norm[q<-.95]=-np.inf
                i=norm.argmax()
                sample=(float(norm[i]),str(p),name,float(u),float(q[i]),float(rate[i]))
                if sample>worst: worst=sample
        result.append(worst)
        print(worst,flush=True)
    with Path(__file__).with_name('scan.csv').open('w') as f:
        out=csv.writer(f);out.writerow(('max_excess_over_q4_v2','p','branch','u','q','Delta_over_q4'));out.writerows(result)
if __name__=='__main__': scan()
