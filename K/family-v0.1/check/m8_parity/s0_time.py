from m8lib import *
import time
for a,b,rho in [(4,641,'.5'),(4,2561,'.5'),(6,161,'.2')]:
    t0=time.time();r=find_eps(a,b,rho);print(a,b,rho,[mp.nstr(x,8) for x in r[:2]],r[2:],'find',round(time.time()-t0,2))
    eT,e1=r[0],r[1];eps=(eT+e1)/2;setdps(b,eps);xi=Xi(a,b,rho);p=1-eps;D=data(xi,p)
    print(' dps',mp.dps,'T',mp.nstr(D['T'],6),'n',mp.nstr(D['n'],6),'R',mp.nstr(b*eps,5),'p^(b-a)',mp.nstr(p**(b-a),4),'c=',mp.nstr(Kexp(xi,[[sqrt(p)]],[D['h']],[D['la']]),3))
    t0=time.time()
    for tt in ['1e-3','1','1e3']:
        print('  tt',tt,mp.nstr(L1_def(xi,p,D,mpf(tt)*p**(b-a)),10))
    print('  L1(sg=.5)',mp.nstr(L1_def(xi,p,D,'.5'),10),' L1(q=0)',mp.nstr(L1_def(xi,p,D,1),5),' per eval',round((time.time()-t0)/5,4))
