"""Refine the existing smooth entropy trial by balancing a finer exact field partition."""
from scipy.special import roots_legendre
import numpy as np,sys,json
from pathlib import Path
p=Path(__file__).parent;src=p.parent/'shape-proof';cfg=json.loads((src/'law.json').read_text())
n=int(sys.argv[1]) if len(sys.argv)>1 else 1536
e0=.758;b=.01;L=5.2504;r=np.sqrt(.55005);q=.9425
z,w=roots_legendre(16);edge=np.linspace(b,L,n+1);x=edge[:-1,None]+np.diff(edge)[:,None]*(z+1)/2
T=(x-2*e0)/.7;c=[float(cfg['lcenter']),*map(float,cfg['coeffs'])]
d=w*np.diff(edge)[:,None]/2*np.exp(-(x-e0)**2/2+np.polynomial.polynomial.polyval(T,[0,*c]))
mass=d.sum(1);u=(d*(x-2*e0)/r).sum(1)/mass
mass/=mass.sum();sx,sy,*old=np.loadtxt(src/'mutant-potential.txt')
z0=(np.arange(len(old))+.5)/len(old);z1=(np.arange(n)+.5)/n
from scipy.interpolate import PchipInterpolator
h=PchipInterpolator(z0,old)(z1);W=sx*(u[:,None]+u)/2+sy*u[:,None]*u;H=h[:,None]+h
K=[np.exp(H+s*W) for s in (1,-1)]
f=[(1+q)/2,(1-q)/2];c=np.ones(n)
for i in range(2000):
    row=[k@(mass*c) for k in K];Z=[(c*mass)@rr for rr in row]
    rates=c*sum(fi*rr/zz for fi,rr,zz in zip(f,row,Z));err=np.max(abs(rates-1))
    if err<1e-13:break
    c/=rates**.8;c/=c[len(c)//2]
else:raise ArithmeticError(err)
print('n,iterations,row error',n,i,err,flush=True)
np.savetxt(p/f'fine-potential-{n}.txt',np.r_[sx,sy,h+np.log(c)],fmt='%.16g')
