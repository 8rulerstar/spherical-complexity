import os,sys
sys.path.insert(0,__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))+'/second-moment/calc')
import numpy as np, iv, model, pair
from iv import IV
from jet import Jet
c,p=0.9,4
for e,q in [(0.4,0.3),(0.6754,0.15),(0.25,0.9),(0.3,0.99)]:
    Ps,v,_=pair.Psi(0.0,e,c,p); 
    qq=0.0
    while qq<q-1e-12:
        qq=round(qq+0.01,10); Ps,v,_=pair.Psi(qq,e,c,p,v0=v)
    pr=pair.PairProblem(q,e,c,p); zeta=np.linalg.solve(pr.Lc.T,v[:4]); mu=v[4:]
    Q=Jet.var(0,IV(q),2,2); E=Jet.var(1,IV(e),2,2)
    U=model.pair_upper(Q,E,[IV(z) for z in zeta],[IV(x) for x in mu])
    S=pair.Sigma(e,c,p)
    import core
    y2=float(core.opt_y2(e,c,p)[0]); R=2*y2+p*(e-y2); u=R/np.sqrt(1.1); _,l,mm=core.J_full(u); tau=float(l-(mm-u))
    L=model.sigma_lower(E,np.array(tau))
    print(f"e={e} q={q}: Psi={Ps:.12f} UB={U.c[0].lo:.12f}..{U.c[0].hi:.12f}  Sigma={S:.12f} LB={L.c[0].lo:.12f}  grad={[float(x.mid()) for x in U.c[1:3]]}")
    h=1e-5; print("   fd dPsi/dq",(pair.Psi(q+h,e,c,p,v0=v)[0]-pair.Psi(q-h,e,c,p,v0=v)[0])/(2*h), " dPsi/de",(pair.Psi(q,e+h,c,p,v0=v)[0]-pair.Psi(q,e-h,c,p,v0=v)[0])/(2*h))
# near zero: tau-param
for e in [0.4,0.6754]:
    y2=float(core.opt_y2(e,c,p)[0]); R=2*y2+p*(e-y2); u=R/np.sqrt(1.1); _,l,mm=core.J_full(u); tau=float(l-(mm-u))
    d,z0,z1,m0,m1,D1=model.path_coeffs(IV(tau))
    print("tau",tau,"e(tau)",d['e'],"Sig",d['Sig'],pair.Sigma(e,c,p),"kD",d['kappa']*d['D'])
    Q=Jet.var(0,IV(0.0),1,4)
    zeta=[z0[i]+Q*z1[i] for i in range(4)]; mu=[m0[i]+Q*m1[i] for i in range(4)]
    U=model.pair_upper(Q,d['e'],zeta,mu)
    print("  coeffs at 0:",[ (float(x.lo),float(x.hi)) for x in U.c])
    # compare with numerical saddle derivative
    P0,v0,_=pair.Psi(0.0,e,c,p); hq=1e-4; P1,v1,_=pair.Psi(hq,e,c,p,v0=v0)
    pr=pair.PairProblem(hq,e,c,p); zt=np.linalg.solve(pr.Lc.T,v1[:4]); pr0=pair.PairProblem(0,e,c,p); zt0=np.linalg.solve(pr0.Lc.T,v0[:4])
    print("  zeta1 fd",(zt-zt0)/hq," formula",float(z1[0].mid()),"  mu1 fd",(v1[4:]-v0[4:])/hq," formula",float(m1[0].mid()))
