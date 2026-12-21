"""A point where x is not the global maximum of the conditional exponent (Section 7)."""
import numpy as np
from scipy.optimize import minimize
from core2 import C2
from replica import quenched
from limit_grid import params
m,E,r=.66729,.47807,.51828
for q,v in quenched(m,3,r,E):
    t,dl,th,cc,D,_=params(m,E,r,q); T=C2(3,r,m,E,np.array([0,th,1-q,0,-cc,th,dl,q,t,D])); F0=T.F([T.x[1:]]); rg=np.random.default_rng(0); best=(F0,T.x[1:])
    for i in range(30):
        y=rg.normal(size=3); y*=np.sqrt(1-m*m)*rg.uniform(.1,.95)/np.linalg.norm(y); o=minimize(lambda y:-T.F([y]),y,method='BFGS')
        if -o.fun>best[0]: best=(-o.fun,o.x)
    print('q %.5f replica %.6f F(x) %.6f sup F %.6f'%(q,v,F0,best[0]),'at',best[1],'x',T.x[1:])
