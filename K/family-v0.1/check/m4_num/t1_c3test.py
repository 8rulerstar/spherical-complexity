from core import *; from c3 import *
import time
t0=time.time()
for (a,rho,b,p) in [(3,0.5,2560,'0.9928'),(5,0.2,2560,'0.9972')]:
    set_dps_for(b,p); p=mpf(p); M=Model(a,rho,b); d=data(M,p); eps=1-p
    w=(a-1)*ua(a); ka=min(mpf(1)/4,(1-w)/(2*w))
    print(a,rho,b,'n',mp.nstr(d.n,5),'R',mp.nstr(d.R,5),'T',mp.nstr(d.T,6))
    s=Pair(M,d,p); x=[d.y,d.h,d.lam,mpf(0)]; g,H=s.grad_hess(x)
    print(' F(ref)-T',mp.nstr(s.F(x)-d.T,5),' grad at ref',[mp.nstr(gi,4) for gi in g],' b0',mp.nstr(d.b0,5))
    for kap,sg in [(-ka,-1),(mpf(-1)/5,-1),(mpf(1)/5,1)]:
        s=Pair(M,d,p+kap*eps); best=s.sup_box(sg)
        print(' kappa',mp.nstr(kap,5),'U-T',mp.nstr(best[0]-d.T,6),'active(h,mu,rho)',best[2],'cert maxeig',mp.nstr(s.concave_cert(),4),' x-ref',[mp.nstr(best[1][i]-r_,4) for i,r_ in enumerate([d.y,d.h,d.lam,0])])
    for kap in [-ka,mpf(-1)/10,mpf(-1)/100,0,mpf(1)/100,mpf(1)/10,mpf(1)/5]:
        v,x,th,info=U0_at(M,d,p+kap*eps)
        print(' U0 kappa',mp.nstr(kap,4),'val-T',mp.nstr(v-d.T,6),'theta',mp.nstr(th,5),info)
    print(time.time()-t0)
