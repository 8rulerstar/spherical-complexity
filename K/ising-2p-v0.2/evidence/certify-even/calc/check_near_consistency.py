# Consistency checks for the near-zero certificate (not part of the proof):
#  (1) the path upper bound U is even in q (point jets at +q and -q);  (2) TM coefficients a0 ~ 2Sigma, a1,a3 contain 0,
#  a2 contains kappa*D/2 (exact first-order path);  (3) U(q) >= Psi(q) numerically.
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.path.insert(0,os.path.join(HERE,'../../second-moment/calc'))
import numpy as np, iv, model, pair
from iv import IV
from jet import Jet
from tm import TM
for tau in [-0.5,0.3,1.0,1.24]:
    T=IV(np.array([tau])); d,z0,z1,m0,m1,D1=model.path_coeffs(T); e=float(d['e'].mid()[0])
    z2,m2=0.3,-0.1
    vals=[]
    for q in (0.17,-0.17):
        Q=Jet.var(0,IV(np.array([q])),1,1)
        zeta=[Q*z1[i]+z0[i]+Q.sqr()*z2 for i in range(4)]; mu=[Q*m1[i]+m0[i]+Q.sqr()*m2 for i in range(4)]
        vals.append(float(model.pair_upper(Q,d['e'],zeta,mu).c[0].mid()[0]))
    q=TM.var(8,0.3,(1,))
    zeta=[q*z1[i]+z0[i]+q.sqr()*z2 for i in range(4)]; mu=[q*m1[i]+m0[i]+q.sqr()*m2 for i in range(4)]
    U=model.pair_upper(q,d['e'],zeta,mu)
    a=[(float(x.lo[0]),float(x.hi[0])) for x in U.a]
    kd=d['kappa']*d['D']*0.5
    Ps=pair.Psi(0.17,e,0.9,4)[0]
    print(f"tau={tau} e={e:.6f}: U(+q)-U(-q)={vals[0]-vals[1]:+.2e}  a0-2Sig in [{a[0][0]-2*float(d['Sig'].hi[0]):+.1e},{a[0][1]-2*float(d['Sig'].lo[0]):+.1e}]"
          f"  a1=[{a[1][0]:+.1e},{a[1][1]:+.1e}] a3=[{a[3][0]:+.1e},{a[3][1]:+.1e}]  a2=[{a[2][0]:+.10f},{a[2][1]:+.10f}] kD/2=[{float(kd.lo[0]):+.10f},{float(kd.hi[0]):+.10f}]  U(.17)-Psi(.17)={vals[0]-Ps:+.2e}")
