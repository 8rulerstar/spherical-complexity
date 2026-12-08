"""Floating proposals for a stepwise zero-temperature Parisi order parameter."""
from math import sqrt,pi,exp
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,minimize
from scipy.special import ndtr,erf,log_ndtr
here=Path(__file__).resolve().parent
def evaluate(q,a,step=.005,R=4.5):
    x=np.arange(round(R/step)+1)*step
    h=1-q[-2];k=a[-1]
    f=k*h/2+np.logaddexp(k*x+log_ndtr(x/sqrt(h)+k*sqrt(h)),-k*x+log_ndtr(-x/sqrt(h)+k*sqrt(h)))/k
    for l in range(len(a)-2,-1,-1):
        h=q[l+1]-q[l]; k=a[l]
        M=int(np.ceil((8.5*sqrt(h)+k*h)/step))
        zz=np.arange(-M,M+1)*step
        w=np.exp(-zz*zz/(2*h))*step/sqrt(2*pi*h)
        yy=np.abs(np.arange(-M,len(x)+M))*step
        fi=np.interp(yy,x,f)+np.maximum(0,yy-x[-1])
        f=np.log(np.convolve(np.exp(k*fi),w,mode='valid'))/k
    return f[0]-.25*np.dot(a,np.diff(q*q))
def family(n,par):
    power,shape,low,high,extra=par
    q=1-(1-np.linspace(0,1,n+1))**power
    qm=q[:-1]+np.diff(q)*shape
    def inv(xx):
        return brentq(lambda y:y*sqrt(pi)*erf(1/y)/2-xx,1e-8,1e5)
    a=np.array([inv(u) for u in qm])*(low+(high-low)*qm+extra*qm*(1-qm))
    return q,a
def main():
    for n in (7,11,16,22):
        def fun(p):
            q,a=family(n,p)
            return evaluate(q,a)
        sol=minimize(fun,[2,.5,1.14,1.14,0.],method='Nelder-Mead',
                   bounds=[(1.2,2.7),(.3,.65),(.8,1.4),(.8,1.5),(-.5,.5)],
                   options={'maxiter':220,'xatol':1e-5,'fatol':1e-11})
        q,a=family(n,sol.x)
        print(n,sol.fun,sol.x,'max mass',a[-1],flush=True)
        assert min(np.diff(a))>0
        np.savetxt(here/f'trial-{n}.csv',np.array([q[:-1],q[1:],a]).T,delimiter=',',fmt='%.12f',header='q_left,q_right,gamma',comments='')
if __name__=='__main__':main()
