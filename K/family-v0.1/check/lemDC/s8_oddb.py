"""s8: (C1) 의 q -> -p 끝, a 짝수이고 b 홀수인 경우. 정확한 L1(q) 를 1 - r^2 = tt * p^(b-a) (r = q/p < 0) 에서 잰다.
순수 a-스핀의 값은 Q_a^u(|r|) -> Q(1) < 0. b 차 부분의 기울기 잡음이 순수 부분의 분산과 같은 크기가 되는 좁은 띠다.
인자: a rho x b"""
import sys
from dc_lib import *
from identities import K
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4])
D=setup(a,rho,x,b,extra=80);p,h,la,al,X=D['p'],D['h'],D['la'],D['al'],D['X'];u=h/sqrt(al*p**a)
def Qs(r):
    D2=1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r);return log((1-r*r)/(1-r**(2*a-2)))/2+u*u*(r**a-r**(2*a-2))/D2
L1=lambda q:K(X,[[sqrt(p),mpf(0)],[q/sqrt(p),sqrt(p-q*q/p)]],[h,h],[la,la])
print('a',a,'rho',rho,'x',x,'b',b,'eps',mp.nstr(D['eps'],4),'T',mp.nstr(D['T'],5),'n',mp.nstr(D['n'],4),'p^(b-a)',mp.nstr(p**(b-a),3),'Q(1) =',mp.nstr(-log(a-1)/2+u*u*mpf(a-2)/(4*(a-1)),6))
print(' 보통 영역: '+'; '.join('r=%s: L1 %s (Q %s)'%(r,mp.nstr(L1(mpf(r)*p),6),mp.nstr(Qs(mpf(r)),6)) for r in('-.5','-.9','-.99','.99')))
best=(-9,0)
for e in range(-8,9):
    for f in(1,3):
        tt=mpf(f)*mpf(10)**e;r=-sqrt(1-tt*p**(b-a));v=L1(r*p)
        if v>best[0]:best=(v,tt)
        print('   1-r^2 = %7s p^(b-a): L1 = %s'%(mp.nstr(tt,3),mp.nstr(v,8)),flush=True)
print(' 최대',mp.nstr(best[0],8),'(tt =',mp.nstr(best[1],3),')')
