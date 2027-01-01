"""(3) 명제 E0 (정확한 끝값) 의 검증: L2(1-) = -(1/2) log(B m t) + Q_0/2 - y^2/(4B) = -om(n) - T.
r = (1-c) R 을 1e-12, 1e-24, 1e-48 로 줄이며 L2(c) + om + T 와 Qt - (Q_0/2 + y^2/(4B)) 가 r 에 비례해 0 으로 가는지 본다 (정확한 모형, 닫힌 꼴 (1.9)).
또 Q_0 = be (E-h) + 1 + n^2 (쌍과 한 점의 이차형식의 차) 를 확인한다."""
import time
from mlib import *
t0=time.time()
for a,rho,b,tag in[(3,'.5',2560,'T0'),(3,'.5',2560,'n.9'),(4,'.5',163840,'T0'),(4,'.2',163840,'n.6'),(8,'.8',163840,'n.99'),(8,'.5',2560,'n.9')]:
    D=point(a,rho,b,tag,extra=260);R,n,T,eps,B,m,t,y,be,E,h=[D[k] for k in('R','n','T','eps','B','m','t','y','be','E','h')]
    out=[]
    for k in(12,24,48):
        c=1-mpf(10)**-k/R;l,S,v,S0,v0,Q0,Qt=L2closed(D,c,'ex',parts=True)
        out.append('r=1e-%d: L2+om+T %s, Qt-(Q0/2+y^2/4B) %s'%(k,nstr(l+om(n)+T,3),nstr(Qt-(Q0/2+y*y/(4*B)),3)))
    lim=-log(B*m*t)/2+Q0/2-y*y/(4*B)
    print('a %d rho %s b %d %s (R %s n %s T %s): %s | Q0-(be(E-h)+1+n^2) %s | 극한식 -(1/2)log(Bmt)+Q0/2-y^2/(4B) = %s, -(om+T) = %s, 차 %s | %.0fs'%(
        a,rho,b,tag,nstr(R,4),nstr(n,3),nstr(T,3),' ; '.join(out),nstr(Q0-(be*(E-h)+1+n*n),2),nstr(lim,12),nstr(-(om(n)+T),12),nstr(lim+om(n)+T,2),time.time()-t0),flush=True)
