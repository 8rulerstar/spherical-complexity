"""s8c: a 짝수, b 홀수일 때 q -> -p 의 좁은 띠 (1 - r^2 = tt p^(b-a), r = q/p) 안에서 정확한 L1 의 최대값 (황금 분할).
예측 (DC.md 5.5, 어림 유도): 띠의 중심 tt_* = 4 rho t^2 p^(a-2)/(1 - v t^2) (z 의 맞은편 짝 임계점의 겹침),
최대값 = -(1 - v t^2) (p b0/(b t))^2 / 4.   인자: a rho x b"""
import sys
from dc_lib import *
from identities import K
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4])
D=setup(a,rho,x,b,extra=80);p,h,la,al,X=D['p'],D['h'],D['la'],D['al'],D['X'];ts=4*D['rho']*D['t']**2*p**(a-2)/(1-D['w']);lo,hi=ts/3,ts*3
L1=lambda tt:K(X,[[sqrt(p),mpf(0)],[-sqrt(1-tt*p**(b-a))*sqrt(p),sqrt(p)*sqrt(tt*p**(b-a))]],[h,h],[la,la])
g=(sqrt(mpf(5))-1)/2;c=hi-g*(hi-lo);d=lo+g*(hi-lo);fc,fd=L1(c),L1(d)
for _ in range(70):
    if fc>fd:hi,d,fd=d,c,fc;c=hi-g*(hi-lo);fc=L1(c)
    else:lo,c,fc=c,d,fd;d=lo+g*(hi-lo);fd=L1(d)
tt=(lo+hi)/2;v=L1(tt);pred=-(1-D['w'])*(p*D['b0']/D['t'])**2/4
print('a',a,'rho',rho,'x',x,'b',b,'n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],4),'p^b',mp.nstr(p**b,3),'| 최대 L1 =',mp.nstr(v,6),'at tt =',mp.nstr(tt,7),'(예측 tt_* =',mp.nstr(ts,7),') | L1 b^2 =',mp.nstr(v*b*b,6),', 예측 -(1-w)(p b0/t)^2/4 =',mp.nstr(pred,6))
