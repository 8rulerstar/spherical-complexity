import numpy as np, m3, iv, pair
from iv import IV
from m3 import model
from jet import Jet
c,p=0.9,3
for e in (0.6800,0.681343732):
  for q in (0.05,-0.05,0.3,-0.3,0.0):
    P,v,nrm=pair.Psi(q,e,c,p); pr=pair.PairProblem(q,e,c,p)
    z=np.linalg.solve(pr.Lc.T,v[:4]); mu=v[4:]
    Q=Jet.var(0,IV(np.array([q])),1,1)
    U=model.pair_upper(Q,IV(np.array([e])),[IV(np.array([x])) for x in z],[IV(np.array([x])) for x in mu])
    print(e,q,P,U.c[0], float(U.c[0].hi[0]-P))
