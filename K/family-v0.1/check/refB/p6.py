# U0 scan on the surface c(h',mu)=0 (h'=h_+(mu)), rho'=0: grid in kappa in [-ka,1/5] and mu in [2 sqrt v, lambda], maximised over y' (1-d)
import sys, os
from c3lib import *
from scipy.optimize import minimize_scalar
a,rho,b,lab=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4]
mp.dps=50; xi=Fam(a,rho,b); eT0,en9=branch_pts(xi)
mp.dps=int(float(b*en9)/2.3*2.2)+60; xi=Fam(a,rho,b); C=consts(xi); w=C['w']; ka=kappa_a(w); eT0,en9=branch_pts(xi)
e={'T0+':eT0*(1+mpf(10)**-6),'n.9':en9,'mid':(eT0+en9)/2}[lab]
D=data(xi,1-e); p=D['p']; sp=sqrt(p); sv2=2*sqrt(D['v']); gap=D['la']-sv2; T=D['T']
best=(-1e9,)
rows=[]
for dm in ['0','.3','.6','.85','.97','1']:
    mu=sv2+gap*mpf(dm); hp=hplus(xi,D,mu)
    if hp is None: rows.append((dm,'infeasible')); continue
    row=[]
    for j in range(13):
        kap=-ka+(mpf(1)/5+ka)*j/12; k=p+kap*e
        f=lambda s:-float(Tex(xi,D,k,sqrt(D['B'])*(D['n']+1/D['n']+D['n']*mpf(float(s))),hp,sp*mu,mpf(0))-T)
        r=minimize_scalar(f,bounds=(-4,4),method="bounded",options=dict(xatol=1e-6,maxiter=60))
        row.append(-r.fun)
        if -r.fun>best[0]: best=(-r.fun,dm,float(kap),float(r.x))
    rows.append((dm,' '.join('%+.4f'%x for x in row)))
print(a,rho,b,lab,'R=%.1f n=%.3f | max over grid of (T_ex-T) on U0 surface = %.3e at dmu=%s kap=%.3f sig=%.3f'%(float(D['R']),float(D['n']),best[0],best[1],best[2],best[3]))
for dm,r in rows: print('   dmu=%s: %s'%(dm,r))
