from common import *
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4]);D=setup(a,rho,x,b,extra=int(sys.argv[5]) if len(sys.argv)>5 else 80);eps=D['eps'];p=D['p']
print('b',b,'dps',mp.dps,'n',mp.nstr(D['n'],8),'w',mp.nstr(D['w'],8),'T',mp.nstr(D['T'],8),'Euler',mp.nstr(D['la']*p-a*D['h'],3),'p^b',mp.nstr(p**b,3))
for c in('0','.001','.01','.1'):
    c=mpf(c);print('  c',c,'L2',mp.nstr(L2(D,p+eps*c),8),'G',mp.nstr(G(c,D),8))
