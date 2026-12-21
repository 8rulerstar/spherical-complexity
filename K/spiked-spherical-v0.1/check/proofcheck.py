"""Checks of the statements in Section 2 (floating point)."""
import numpy as np
from math import log,e
from spiked import expo
# A. explicit example p=3, r=3/2, m=1/2, E=0, exact fractions
from fractions import Fraction as F
r,m=F(3,2),F(1,2); S=r*m**3; dS=3*r*m**2; t2=1-m*m
q=dS**2*t2/6+S**2/2; d=-m**3*S-m**2*t2*dS; V=1-m**6-3*m**4*t2; loss=d*d/(2*V)
ann=.5*log(2*e*float(t2))-.5-float(q)
print('A: quadratic',q,'d',d,'V',V,'loss',loss,'annealed',ann,'pinned',ann-float(loss),'code',expo(.5,0,3,0,1.5,0.)[0],expo(.5,0,3,0,1.5,0.,pinned=True)[0])
# B. exceptional curve: gap vanishes only at E*=S+S'(1-m^2)/m
for c,p,r2,rp in [(0,3,0,1.5),(.7,3,.4,.4),(.5,4,.5,1.)]:
    b=1-c; A=2*c+p*b; B=2*c+p*(p-1)*b
    for m in (.4,np.sqrt(1-A/B) if A<B else .6):
        S=r2*m*m+rp*m**p; dS=2*r2*m+p*rp*m**(p-1); Es=S+dS*(1-m*m)/m
        gap=lambda E:expo(m,c,p,r2,rp,E)[0]-expo(m,c,p,r2,rp,E,pinned=True)[0]
        g=[(gap(E),E) for E in np.arange(-3,4,.05)]
        print('B: c=%.1f p=%d m=%.4f E*=%.4f gap(E*)=%.2e  min gap on grid %.2e at E=%.2f'%(c,p,m,Es,gap(Es),*min(g)))
# C. Hessian: only the (e,e) entry correlates with W_k(v); nothing correlates with value/gradient at u
rng=np.random.default_rng(2); N=5; m=.6; t=.8; I=np.eye(N); u=I[0]; ee=I[1]; v=m*u+t*ee; X=[]
for _ in range(40):
    G=rng.normal(size=(20000,N,N,N)); T=sum(np.transpose(G,(0,)+tuple(1+i for i in s)) for s in [(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)])/6
    H=6*np.einsum('aijk,k->aij',T,u); X.append(np.stack([H[:,1,1],H[:,1,2],H[:,2,2],H[:,2,3],np.einsum('aijk,i,j,k->a',T,v,v,v,optimize=True),T[:,0,0,0],3*T[:,0,0,1]]))
C=np.cov(np.concatenate(X,1)); print('C: cov of (H_ee,H_ea,H_aa,H_ab) with (h,y,z)\n',C[:4,4:].round(3),'\n theory H_ee,h =',6*m*t*t,'; var H_ab, H_aa',C[3,3].round(3),C[2,2].round(3),'theory 6, 12')
# D. V_k>0
x=np.linspace(0,.999,2000); print('D: min V_k/(1-x)^2',[round(float(min((1-k*x**(k-1)+(k-1)*x**k)/(1-x)**2)),3) for k in (2,3,4,6)])
