"""[수치만] Entropic transport for two exact truncated-normal marginals."""
import os
import sys
sys.dont_write_bytecode=True
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[variable]='1'
from pathlib import Path
import math
import csv
import numpy as np
from scipy.special import ndtr, ndtri, xlogy
from scipy.optimize import brentq
HERE=Path(__file__).parent
E=.75
Q=.83

def bins(n,e):
    mean=2*e
    variance=2-mean
    phi=lambda x:np.exp(-x*x/2)/math.sqrt(2*math.pi)
    def scaled(t):
        u=t+phi(t)/ndtr(t)
        return u,1-(u-t)*u
    t=brentq(lambda t:scaled(t)[1]/scaled(t)[0]**2-variance/mean**2,0,5,xtol=1.e-14)
    scale=scaled(t)[0]/mean
    cut=np.r_[-t,ndtri(ndtr(-t)+ndtr(t)*np.arange(1,n)/n),np.inf]
    density=phi(cut)
    product=np.r_[cut[:-1]*density[:-1],0]
    z=(density[:-1]-density[1:])*n/ndtr(t)
    zz=1+(product[:-1]-product[1:])*n/ndtr(t)
    return (t+z)/scale,(t*t+2*t*z+zz)/scale**2,t,scale

def try_law(n,e,q,homogeneous=False):
    m,s2,t,scale=bins(n,e)
    rs=np.array([q,-q]); w=(1+rs)/2
    z=np.array([e,e]); u=np.ones(n); g=np.ones(2)
    for count in range(80):
        costs=[]; matrices=[]
        for shift,r,ws in zip(z,rs,w):
            y=m-shift
            v=s2-2*shift*m+shift**2
            c=-math.log(2*math.pi)-.5*math.log(1-r*r)-(v[:,None]+v[None,:]-2*r*np.outer(y,y))/(2*(1-r*r))
            costs.append(c)
            matrices.append(ws*np.exp(c)/n**2)
        if homogeneous:
            witness=[]
            for W,M in zip(w,matrices):
                h=np.ones(n)
                for it in range(2000):
                    row=h*(M@h)
                    if max(abs(row-W/n))<1.e-15:break
                    h*=np.sqrt((W/n)/row)
                witness.append(M*np.outer(h,h))
        else:
            for it in range(3000):
                rows=np.array([u*(M@u) for M in matrices])
                g=w/rows.sum(axis=1)
                total=g@rows
                if max(abs(total-1/n))<2e-15:break
                u*=np.sqrt((1/n)/total)
            witness=[gv*M*np.outer(u,u) for gv,M in zip(g,matrices)]
        D=np.array(witness);sums=D.sum(axis=2)
        target=(sums@m)/(2*w)
        if max(abs(target-z))<1e-13: break
        z=target
    blockerr=max(abs(sums.sum(axis=1)-w))
    siteerr=max(abs(sums.sum(axis=0)-1/n))
    assert max(blockerr,siteerr)<2e-13
    rel=sum(float(np.sum(xlogy(d,d*n*n/W))) for d,W in zip(D,w))
    cost=sum(float(np.sum(c*d)) for c,d in zip(costs,D))
    entropy=-sum(xlogy(w,w))
    gap=entropy-math.log(2)-sum(z*z)/2+cost-rel+math.log(2*math.pi)+(2-2*e)+(2*e)**2/2
    return gap,z,siteerr,blockerr,D,costs,t,scale

if __name__=='__main__':
    output=csv.writer(sys.stdout)
    output.writerow(['level','bins','q','homogeneous_blocks','gap','shift_plus','shift_minus','marginal_error','block_error'])
    for n in [8,16,32,64,128,256,512]:
        for q,hom in ([(0.,False)] if n==8 else [])+[(Q,False),(Q,True)]:
            gap,z,siteerr,blockerr,*_=try_law(n,E,q,hom)
            output.writerow(['[수치만]',n,q,hom,gap,*z,siteerr,blockerr]);sys.stdout.flush()
