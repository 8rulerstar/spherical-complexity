"""0절, 6절 검증. 인자: a rho [b 목록, 기본 2560,40960,655360. v6_out.txt 는 2560,40960,655360,10485760 으로 돌린 것 (그때는 약 70초)].
(i) T 의 정확한 항등식 (0.6): T = (1/2) log(t/m) - (1/2)(t-m)[t J/eps^2 + m (1 - Dl/eps)/eps].
(ii) 선험 가둠 (0.8): T >= 0 이면 R^2 >= rho t^2 b psi/(2 log(t^2 B)) (psi = 1 - e^{-s}(1+s), s = (b-1) eps). T = 0 점에서 좌변/우변 (>= 1 이어야) 과 R sqrt(log b / b).
(iii) (C2) 의 직접 확인: 정확한 L2 (닫힌 꼴 (1.9)) 를 c 전 구간의 격자에서. max_{|c|>=1/4} L2 와 위치, 같은 범위의 sup G + (3.4) 의 차, 끝값 -om(n) - T,
      max_{|c|<=1/4} L2/c^2 와 -(1-w)/2, 그리고 L2 > 0 인 격자점 수 (0 이어야)."""
import sys,time
from p2lib import *
from tc import near_eps
a=int(sys.argv[1]);rho=sys.argv[2];BS=[int(s) for s in sys.argv[3].split(',')] if len(sys.argv)>3 else [2560,40960,655360]
t0=time.time()
for b in BS:
    X=mix(a,rho,b)
    for tag in('T0','T.05','n.6','n.9'):
        mp.dps=40;eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
        if eps is None:print(a,rho,b,tag,'점 없음');continue
        D=setup_eps(a,rho,b,eps,extra=110);R,n,p,w,t,m,T=D['R'],D['n'],D['p'],D['w'],D['t'],D['m'],D['T']
        if T<-mpf(10)**-20:print(a,rho,b,tag,'T<0, 건너뜀 (n %s)'%nstr(n,4));continue
        rh=D['rho'];al=(1-rh)/a;J=al*(1-p**a-a*p**(a-1)*eps)+rh/b*(1-p**b-b*p**(b-1)*eps);Dl=X(0,mpf(1))-X(0,p)
        Tid=log(t/m)/2-(t-m)*(t*J/eps**2+m*(1-Dl/eps)/eps)/2
        s=(b-1)*eps;psi=1-exp(-s)*(1+s);rhs=rh*t*t*b*psi/(2*log(t*t*D['B']))
        f=lambda c:L2closed(D,c,'ex')
        cs=[sg*mpf(j)/200 for j in range(50,200) for sg in(1,-1)]+[sg*(1-mpf(10)**(-mpf(j)/4)) for j in range(9,40) for sg in(1,-1)]+[1-mpf(10)**(mpf(j)/6)/R for j in range(-60,30)]
        best=(mpf(-99),0);pos=0;gap=mpf(-99)
        for c in cs:
            if not(mpf(1)/4<=abs(c)<1):continue
            v=f(c);best=max(best,(v,c));pos+=v>0;gap=max(gap,v-Gfun(c,w,R,n))
        cq=[sg*mpf(s) for s in('.0001','.001','.01','.03','.06','.1','.15','.2','.25') for sg in(1,-1)];mq=mpf(-99)
        for c in cq:
            v=f(c);mq=max(mq,v/c**2);pos+=v>0
        print('a %d rho %s b %d %s | R %s n %s T %s | (i) T-(0.6) %s | (ii) R^2/우변 %s, R sqrt(log b/b) %s | (iii) max_{|c|>=1/4} L2 %s (c %s, r %s), max(L2-G) R %s, -om(n)-T %s | max_{|c|<=1/4} L2/c^2 %s, -(1-w)/2 %s | L2>0 인 점 %d | %.0fs'%(
            a,rho,b,tag,nstr(R,5),nstr(n,4),nstr(T,3),nstr(T-Tid,2),nstr(R*R/rhs,4),nstr(R*sqrt(log(mpf(b))/b),4),nstr(best[0],5),nstr(best[1],6),nstr((1-best[1])*R,3),nstr(gap*R,4),nstr(-om(n)-T,5),nstr(mq,5),nstr(-(1-w)/2,5),pos,time.time()-t0),flush=True)
