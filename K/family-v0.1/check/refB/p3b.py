# P3 (5.3): random search for violations of the dual bound in the constraint set, both signs of kappa; then local maximisation of (LHS-RHS).
import sys, random, math
from c3lib import *
import numpy as np
from scipy.optimize import minimize
a,rho,b=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]); NS=int(sys.argv[4]) if len(sys.argv)>4 else 600
which=sys.argv[5] if len(sys.argv)>5 else 'n.9'
mp.dps=50
xi=Fam(a,rho,b); C=consts(xi); w=C['w']; ka=kappa_a(w)
eT0,en9=branch_pts(xi)
e={'T0+':eT0*(1+mpf(10)**-6),'n.9':en9,'mid':(eT0+en9)/2}[which]
mp.dps=int(float(b*e)/2.3)+45
xi=Fam(a,rho,b); C=consts(xi); eT0,en9=branch_pts(xi); e={'T0+':eT0*(1+mpf(10)**-6),'n.9':en9,'mid':(eT0+en9)/2}[which]
D=data(xi,1-e); p=D['p']; sv2=2*sqrt(D['v']); gapla=D['la']-sv2
random.seed(7)
for kap in [-ka,mpf(-1)/10,mpf(1)/10,mpf(1)/5,mpf(1)/4]:
    U=Dual(xi,D,p+kap*e); k=U.k
    assert U.vth<1 and U.CH>=0
    sgn=-1 if U.Cr>0 else 1        # sign of rho' allowed: C_r rho' <= 0
    def pt(x):
        # x=(sig, etan>=0, dmu>=0 [mu=2sqrt v+gapla*dmu], rr>=0 [rho'=sgn*sqrt(eps va)*rr])
        sig,etan,dmu,rr=[mpf(float(t)) for t in x]
        yp=sqrt(D['B'])*(D['n']+1/D['n']+D['n']*sig); hp=D['h']-e*etan; mu=sv2+gapla*dmu; rp=sgn*sqrt(e*C['va'])*rr
        lp=sqrt(p)*(mu+U.cmu*rp)
        return yp,hp,lp,rp
    def gap(x):
        yp,hp,lp,rp=pt(x)
        return Tex(xi,D,k,yp,hp,lp,rp)-D['T']-U.rhs(yp,hp,rp)
    worst=-1e9; wx=None; cnt=0
    for it in range(NS):
        sc=10**random.uniform(-3,1.5)
        x=[random.gauss(0,1)*sc, abs(random.gauss(0,1))*10**random.uniform(-3,1.5)*random.choice([0,1,1]), max(0.0,1+random.gauss(0,1)*10**random.uniform(-3,1)) if random.random()<.8 else random.uniform(0,1)*10**random.uniform(-4,0), abs(random.gauss(0,1))*10**random.uniform(-4,0.5)*random.choice([0,1,1])]
        g=float(gap(x)); cnt+=1
        if g>worst: worst=g; wx=x
    # local maximisation of gap from the worst point and from the reference-like point (squares enforce constraints)
    tr=lambda u:[u[0],u[1]**2,u[2]**2,u[3]**2]
    best=worst
    for x0 in [wx,[0,0,1,0],[0.3,0.01,1.2,0.01]]:
        u0=[x0[0],math.sqrt(x0[1]),math.sqrt(x0[2]),math.sqrt(x0[3])]
        res=minimize(lambda u:-float(gap(tr(u))),u0,method='Nelder-Mead',options=dict(maxiter=250,xatol=1e-7,fatol=1e-12))
        if -res.fun>best: best=-res.fun; wx=tr(res.x)
    print(a,rho,b,which,'R=%.1f n=%.3f kap=%+.4f sign(rho\')=%+d vth=%.2e | samples=%d (all in constraint set) max(LHS-RHS) random=%.4e, after local max=%.4e at (sig,eta-,dmu,r)=%s | Psitot=%.5f'%(float(D['R']),float(D['n']),float(kap),sgn,float(U.vth),cnt,worst,best,np.round(wx,4),float(U.Psitot)),flush=True)
