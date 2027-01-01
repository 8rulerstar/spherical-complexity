# check 1: data identities, closed form (par-closed) vs the definition of [E], on -p<q<0.
from lib9 import *
import random
random.seed(9)
worst=mpf(0); cnt=0
for (a,rho,b) in [(4,'0.5',41),(4,'0.5',641),(4,'0.2',2561),(6,'0.6',641),(6,'0.8',2561),(8,'0.5',1281),(4,'0.5',10241)]:
    pts=find_points(a,rho,b,3)
    for d in pts:
        c0=cval(d)
        # identities used: c(h,lambda)=0, Hg formula, lambda relation, (par-F2)
        idHg=d.Hg-d.rho*d.p**b*(d.b0/b+d.t/d.p)
        idF2=d.uo**2-(1+d.v*d.t**2-2*log(d.t)+log(d.p/d.xi1(d.p))-d.g2)
        idthat=d.that-d.t*(1+d.e)
        print(f"a={a} rho={rho} b={b} R={float(d.R):.2f} n={float(d.n):.3f} T={float(d.T):.4f} t2v={float(d.t**2*d.v):.3f} c={float(c0):.1e} idHg={float(idHg/d.Hg):.1e} F2={float(idF2):.1e} that={float(idthat):.1e}")
        xs=[mpf(random.random()) for _ in range(6)]+[1-mpf(10)**(-k) for k in (2,4,6,9,12)]
        # also sigma at the band scale K~1
        sigK=4*d.Hg/(d.p*d.Ks); xs+= [sqrt(1-sigK*f) for f in (mpf('0.3'),1,3) if sigK*f<1]
        for x in xs:
            sig=1-x*x
            A=L1_def(d,-d.p*x); Bc=L1_closed(d,sig)
            err=abs(A-Bc)/max(1,abs(A)); worst=max(worst,err); cnt+=1
print("points compared",cnt,"worst relative difference",float(worst))
# also L1(0)=0, L1'(0)=0 by definition (odd b), and q>0 sanity
d=find_points(4,'0.5',641,3)[1]
hq=mpf(10)**(-12)
print("L1(0)=",float(L1_def(d,mpf(0))),"L1'(0)~",float((L1_def(d,hq)-L1_def(d,-hq))/(2*hq)))
