# sanity: identities (3.3) of [E], L1(0)=0 (limit), L2(p)=0, at a few points
from core import *
import time
t0=time.time()
for (a,rho,b,p) in [(3,0.5,2560,'0.993'),(4,0.6,40960,'0.9987'),(8,0.8,655360,'0.9997'),(3,0.5,10**7,'0.99993'),(3,0.5,20,'0.8')]:
    dps=set_dps_for(b,p); p=mpf(p)
    M=Model(a,rho,b); d=data(M,p)
    c=c1pt(M,p,d.h,d.lam); T,mu=T6(M,p,d.E,d.y,p,d.h,mp.sqrt(d.p)*d.lam,0)
    print(a,rho,b,p,'dps',dps,'n',mp.nstr(d.n,6),'t2v',mp.nstr(d.t2v,6),'R',mp.nstr(d.R,6),'T',mp.nstr(d.T,8))
    print('  c(h,lam)',mp.nstr(c,5),' T6-T',mp.nstr(T-d.T,5),' mu-lam',mp.nstr(mu-d.lam,5),
          ' L1(1e-6)',mp.nstr(L1(M,d,mpf(10)**-6),5),' L2(p+1e-12)',mp.nstr(L2(M,d,p+mpf(10)**-12),5),' sig*eps',mp.nstr(sigma_tau(M,d)*d.eps,6), 'rho*t_a',mp.nstr(mpf(rho)*mp.sqrt(ua(a)/(1-mpf(rho))),6))
    print('  time',time.time()-t0)
