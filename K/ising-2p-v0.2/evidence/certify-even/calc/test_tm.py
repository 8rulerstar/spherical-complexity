import numpy as np, iv, tm
from iv import IV
from tm import TM
from scipy.special import owens_t, ndtr
def P2(h,k,r):
    sq=np.sqrt(1-r*r); ah=(k-r*h)/(h*sq); ak=(h-r*k)/(k*sq); beta=0.5 if h*k<0 else 0.0
    return 0.5*ndtr(h)+0.5*ndtr(k)-owens_t(h,ah)-owens_t(k,ak)-beta
n=8; Q=0.3
q=TM.var(n,Q)
f=tm._Phi2(0.3+0.7*q-q*q, 1.1-0.4*q, 0.2*q+0.1*q*q*q).log()
print("R",f.R)
for x in [0,0.05,0.1,0.2,0.3]:
    val=np.log(P2(0.3+0.7*x-x*x,1.1-0.4*x,0.2*x+0.1*x**3))
    pr=sum(float(f.a[k].mid())*x**k for k in range(n+1))
    print(x,val,pr,val-pr, x**(n+1)*float(f.R.lo), x**(n+1)*float(f.R.hi))
g=(1.0+q).log()
print([float(c.mid()) for c in g.a], g.R)
