# proof-side threshold: sign of the dual upper bound Psi_ex+c_g^2/(2vth') at kappa=-kappa_a, 1/5 as b grows (a, rho fixed)
import sys
from c3lib import *
a,rho=int(sys.argv[1]),sys.argv[2]
for b in [int(x) for x in sys.argv[3].split(',')]:
    mp.dps=50; xi=Fam(a,rho,b); C=consts(xi); w=C['w']; ka=kappa_a(w)
    try: eT0,en9=branch_pts(xi)
    except AssertionError: print(a,rho,b,'no near-branch n=.9 point'); continue
    mp.dps=int(float(b*en9)/2.3)+60; xi=Fam(a,rho,b); C=consts(xi); eT0,en9=branch_pts(xi)
    en99=None
    for lab,e in [('T0+',None if eT0 is None else eT0*(1+mpf(10)**-6)),('n.9',en9)]:
        if e is None: print(a,rho,b,lab,'none'); continue
        D=data(xi,1-e); o=[]
        for kap in (-ka,mpf(1)/5):
            U=Dual(xi,D,D['p']+kap*e); o.append('kap=%+.3f Psitot=%+.6f vth=%.1e CH>0:%s'%(float(kap),float(U.Psitot),float(U.vth),U.CH>0))
        print(a,rho,b,lab,'R=%.1f n=%.3f eps=%.3e T=%.3f |'%(float(D['R']),float(D['n']),float(e),float(D['T'])),' ; '.join(o),'| psi=%.6f, %.6f'%(float(psi(-ka,w)),float(psi(mpf(1)/5,w))),flush=True)
