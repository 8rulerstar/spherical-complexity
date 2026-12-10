# Consistency check (not part of the proof): cert_low.pair_upper_d (variable d=1-q, exact cancellation-free C)
# against model.pair_upper (variable q) at point boxes; jet coefficients must agree up to the sign of d/dq = -d/dd.
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.argv=['x']
import numpy as np, cert_low as L, model
from iv import IV; from jet import Jet
e=0.2094; rng=np.random.default_rng(1); sg=[1,-1,1,1,-1,1]   # order: 1,q,e,qq,qe,ee
for q in [0.3,0.5,0.7,0.9,0.95]:
    z=rng.normal(size=4)*0.3+0.8; mu=-np.abs(rng.normal(size=4))*0.5-0.5
    Q=Jet.var(0,IV(np.array([q])),2,2); D=Jet.var(0,IV(np.array([1-q])),2,2); E=Jet.var(1,IV(np.array([e])),2,2)
    a=model.pair_upper(Q,E,[IV(np.array([x])) for x in z],[IV(np.array([x])) for x in mu])
    b=L.pair_upper_d(D,E,[IV(np.array([x])) for x in z],[IV(np.array([x])) for x in mu])
    diff=max(abs(a.c[i].lo[0]-sg[i]*b.c[i].lo[0]) for i in range(6)); wid=max(b.c[i].hi[0]-b.c[i].lo[0] for i in range(6))
    print(f"q={q}: max coef diff {diff:.2e}, max width new {wid:.1e}")
