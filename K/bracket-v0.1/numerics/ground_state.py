"""Ground state energy of 0.6q^2+0.36q^3+0.04q^8 from the zero temperature formula (floating point, not certified).
E_GS = min of (1/2) int_0^1 (xi''(q) e(q) + 1/e(q)) dq over e(q) = c_0 + sum_s c_s min(1,(1-q)/(1-s)), c >= 0.
Upper value: a trial e found by Newton steps with NNLS. Lower value: if sc is such that xi'' - sc/e^2 has nonnegative
integral against all generators, then the minimum is at least sqrt(sc) int 1/e. The integrals are Riemann sums."""
import numpy as np
from scipy.optimize import nnls
x2=lambda q:1.2+2.16*q+2.24*q**6
def ray(q,s): return np.c_[np.ones(len(q)),np.minimum(1,(1-q)[:,None]/(1-s))]
n=3000; q=(np.arange(n)+.5)/n; h=1/n; f=x2(q); s=np.r_[np.linspace(0,.99,298),.995]; B=ray(q,s)
V=lambda e:.5*(f*e+1/e).sum()*h
c=np.zeros(B.shape[1]); c[0]=.1; c[1]=.6; e=B@c
for it in range(60):
    H=(1/e**3)*h; g=.5*(f-1/e**2)*h; W=np.sqrt(H)
    cn,_=nnls(W[:,None]*B,W*e-g/W,maxiter=20000); en=B@cn; t=1.
    while t>1e-9 and (((1-t)*e+t*en).min()<=0 or V((1-t)*e+t*en)>V(e)+1e-15): t/=2
    d=V(e)-V((1-t)*e+t*en); c=(1-t)*c+t*cn; e=B@c
    if d<1e-14: break
m=40000; Q=(np.arange(m)+.5)/m; E=1; e2=np.zeros(m)
for ci,col in zip(c,range(len(c))):
    if ci>0: e2+=ci*(1 if col==0 else np.minimum(1,(1-Q)/(1-s[col-1])))
F=x2(Q); w=1/e2**2; sc=(F.sum()/w.sum())
for S in np.linspace(0,.9999,4001):
    r=np.minimum(1,(1-Q)/(1-S)); sc=min(sc,(F*r).sum()/(w*r).sum())
print('upper %.6f  lower %.6f' % (.5*(F*e2+1/e2).mean(), sc**.5*(1/e2).mean()))
