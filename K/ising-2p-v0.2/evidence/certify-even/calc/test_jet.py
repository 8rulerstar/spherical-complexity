import numpy as np, iv, jet
from iv import IV
from jet import Jet
# univariate check: f(q)=log Phi2(h(q),k(q);r(q)) Taylor coefficients at a point vs finite differences
from scipy.stats import multivariate_normal
from scipy.special import owens_t, ndtr
def P2(h,k,r):
    sq=np.sqrt(1-r*r); ah=(k-r*h)/(h*sq); ak=(h-r*k)/(k*sq); beta=0.5 if h*k<0 else 0.0
    return 0.5*ndtr(h)+0.5*ndtr(k)-owens_t(h,ah)-owens_t(k,ak)-beta
f=lambda q: np.log(P2(0.3+0.7*q-q*q, 1.1-0.4*q, 0.2+0.5*q))
q0=0.13
Q=Jet.var(0,IV(q0),1,4)
J=jet.Phi2(0.3+0.7*Q-Q*Q, 1.1-0.4*Q, 0.2+0.5*Q).log()
h=1e-2; fd=[(f(q0+h)-f(q0-h))/(2*h),(f(q0+h)-2*f(q0)+f(q0-h))/(2*h*h)]
print([ (c.lo[()] if c.lo.ndim==0 else c.lo, c.hi) for c in J.c[:3]], f(q0), fd)
# bivariate order 2 check
X=Jet.var(0,IV(0.2),2,2); Y=Jet.var(1,IV(0.5),2,2)
g=(X*Y+X.sqr()).exp().sqrt()/(1.0+Y)
fx=lambda x,y: np.sqrt(np.exp(x*y+x*x))/(1+y)
print([float(c.mid()) for c in g.c], fx(0.2,0.5))
# over a box: coefficient enclosure must contain pointwise values
B=IV(0.1,0.3); X=Jet.var(0,B,1,4); g=(X.sqr()+1).log()
for x in np.linspace(0.1,0.3,7):
    Xp=Jet.var(0,IV(x),1,4); gp=(Xp.sqr()+1).log()
    print(all((g.c[i].lo<=gp.c[i].lo) and (g.c[i].hi>=gp.c[i].hi) for i in range(5)), end=' ')
print()
