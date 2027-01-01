"""s8b: s8 의 띠를 촘촘히. 1 - r^2 = tt p^(b-a), r < 0. L1 의 최대를 찾는다. 인자: a rho x b [n 목표는 x 로 조절]"""
import sys
from dc_lib import *
from identities import K
from mpmath import findroot,diff
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4])
D=setup(a,rho,x,b,extra=80);p,h,la,al,X=D['p'],D['h'],D['la'],D['al'],D['X'];u=h/sqrt(al*p**a)
L1=lambda tt:K(X,[[sqrt(p),mpf(0)],[-sqrt(1-tt*p**(b-a))*sqrt(p),sqrt(p)*sqrt(tt*p**(b-a))]],[h,h],[la,la])
vals=[(L1(mpf(j)/10),mpf(j)/10) for j in range(12,80,2)];best=max(vals)
print('a',a,'rho',rho,'x',x,'b',b,'eps',mp.nstr(D['eps'],4),'T',mp.nstr(D['T'],5),'n',mp.nstr(D['n'],4),'Q(1)',mp.nstr(-log(a-1)/2+u*u*mpf(a-2)/(4*(a-1)),6),'| 띠 안의 최대 L1 =',mp.nstr(best[0],8),'at 1-r^2 =',mp.nstr(best[1],3),'p^(b-a), 즉 q/p + 1 =',mp.nstr(best[1]*p**(b-a)/2,3))
print('   '+' '.join('%s:%s'%(mp.nstr(t,2),mp.nstr(v,4)) for v,t in vals[::3]))
