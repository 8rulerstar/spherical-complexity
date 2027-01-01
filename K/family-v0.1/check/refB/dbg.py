from c3lib import *
mp.dps=120
xi=Fam(6,'.7',163840); eT0,en9=branch_pts(xi); D=data(xi,1-en9)
la=D['la']; sv2=2*sqrt(D['v']); print(mp.nstr(la,8),mp.nstr(sv2,8), mp.nstr(D['t']**2*D['v'],8))
for dm in ['1','1.0000001','.9','1.2']:
    mu=sv2+(la-sv2)*mpf(dm)
    f0,f1,f2=c1pt(xi,D,mpf(0),mu),c1pt(xi,D,mpf(1),mu),c1pt(xi,D,mpf(-1),mu)
    A=(f1+f2)/2-f0; Bq=(f1-f2)/2
    print(dm,mp.nstr(A,6),mp.nstr(Bq,6),mp.nstr(f0,6),mp.nstr(Bq*Bq-4*A*f0,6), hplus(xi,D,mu) and mp.nstr(hplus(xi,D,mu)-D['h'],6))
