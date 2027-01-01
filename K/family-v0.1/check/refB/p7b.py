from core import *
for a,rho,b in [(3,'.3',10240),(5,'.5',163840),(12,'.4',163840),(6,'.7',10240)]:
    mp.dps=50; xi=Fam(a,rho,b); eT0,en9=branch_pts(xi); mp.dps=int(float(b*en9)/2.3)*2+80; xi=Fam(a,rho,b); eT0,en9=branch_pts(xi)
    for e in (eT0,en9):
        D=data(xi,1-e); p=D['p']; zeta=p*D['la']-a*D['h']
        print(a,rho,b,'R=%.1f'%float(D['R']),'(0.4) rel resid',mp.nstr(zeta/(xi.rho*(b-a)*p**(b-1)*(D['t']+p*D['b0']/b))-1,3),' H_g0/(rho p^b (b0/b+t/p)) -1 =',mp.nstr(zeta/(b-a)/(xi.rho*p**b*(D['b0']/b+D['t']/p))-1,3))
