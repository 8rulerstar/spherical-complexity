"""(C0)(C1)(C2) 정확한 계산. 인자: a rho b [점 목록, 기본 T0,T.01,T.1,n.8,n.95] [dps 덧셈 기본 90].
점: T<값> 은 가까운 가지에서 T = 값, n<값> 은 n = 값.
출력: L1/q^2 최대, L2/c^2 최대와 위치, c >= .5 의 L2 최대와 위치, c = +-.001 의 곡률, 합성식 G 와의 차."""
import sys,time
from tc import *
a=int(sys.argv[1]);rho=sys.argv[2];b=int(sys.argv[3]);PTS=(sys.argv[4] if len(sys.argv)>4 else 'T0,T.01,T.1,n.8,n.95').split(',')
EX=int(sys.argv[5]) if len(sys.argv)>5 else 90
QP=[s for s in '.001 .01 .05 .1 .2 .3 .4 .5 .6 .7 .8 .9 .95 .98 .99 .999 .9999 .999999'.split()]
CC=[s for s in '.001 .01 .03 .05 .1 .2 .3 .4 .5 .6 .7 .8 .9 .95 .98 .99 .999'.split()]
RR=[s for s in '1e-5 1e-3 .01 .03 .1 .2 .35 .5 .7 1 1.4 2 2.7 3.5 5 7 10 15 25 50'.split()]
X=mix(a,rho,b);t0=time.time();wA=wa(a)
for tag in PTS:
    eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
    if eps is None:print('a %d rho %s b %d %s: 점 없음'%(a,rho,b,tag));continue
    setdps(b,eps,EX,1);p=1-eps;D=data(X,p);h,la,E,y,T=D['h'],D['la'],D['E'],D['y'],D['T'];s=sqrt(p);B=X(2,mpf(1));v=X(2,p);ap=X(1,p)
    n=D['m']*sqrt(B);t,m,be,b0=D['t'],D['m'],D['be'],D['b0'];w=t*t*v;R=b*eps;ww=m/(1-p);ss=be+ww
    zz=(p,sqrt(p-p*p));xx=(1-p,-zz[1]);om=(t/p*zz[0]-ss*xx[0],t/p*zz[1]-ss*xx[1])
    sig=(b0-be)*v*zz[1]**2+X(3,p)*zz[1]**2*om[0]+2*v*zz[1]*om[1]-y+m*(B-v*v*(p-p*p)/(ap-ap*ap))
    one=K(X,[[s]],[h],[la]);m1=(mpf(-99),0)
    for sg in(1,-1):
        for f in QP:
            q=sg*p*mpf(f);cc=q/s;val=K(X,[[s,mpf(0)],[cc,sqrt(p-cc*cc)]],[h,h],[la,la])-2*one;m1=max(m1,(val/q**2,q/p))
    cs=[sg*mpf(c) for sg in(1,-1) for c in CC]+[1-mpf(r)/R for r in RR if mpf(r)/R<mpf('.4')]
    m2=(mpf(-99),0,0);lay=(mpf(-99),0,0);eG=(mpf(0),0,0);cur={}
    L2f=lambda c:K(X,triple(p+eps*c,p),[h,E,E],[la,y,y])-2*T+one
    for c in cs:
        q=p+eps*c;val=L2f(c);r=(1-q)*b
        m2=max(m2,(val/c**2,c,r))
        if c>=mpf('.5'):lay=max(lay,(val,c,r))
        if abs(c)>=mpf('.3'):
            g=G(c,w,R,n);eG=max(eG,(abs(val-g),c,r))
        if abs(abs(c)-mpf('.001'))<mpf(10)**-20:cur[1 if c>0 else -1]=val/c**2
    # 층 최대 다듬기 (log r 삼분 탐색)
    if lay[2]>mpf('2e-5') and lay[2]<R/4:
        lo,hi=log(lay[2])-mpf('.7'),log(lay[2])+mpf('.7')
        for _ in range(30):
            m_a=lo+(hi-lo)/3;m_b=hi-(hi-lo)/3
            if L2f(1-exp(m_a)/R)<L2f(1-exp(m_b)/R):lo=m_a
            else:hi=m_b
        rr=exp((lo+hi)/2);vv=L2f(1-rr/R)
        if vv>lay[0]:lay=(vv,1-rr/R,rr)
    print('a %d rho %s b %d %s | n %s T %s eps %s x %s R %s w %s | C0: b0 %s sig*eps %s t sqrt v %s | L1/q^2 max %s (q/p %s) | L2/c^2 max %s (c %s, r %s) | c>=.5 L2 max %s (c %s, r %s) | L2/c^2 at c=+-.001: %s %s, -(1-w)/2 = %s | max|L2-G| (|c|>=.3) %s (c %s, r %s), x R = %s | dps %d %.0fs'%(
        a,rho,b,tag,mp.nstr(n,5),mp.nstr(T,4),mp.nstr(eps,4),mp.nstr(eps*sqrt(mpf(b)),4),mp.nstr(R,5),mp.nstr(w,4),mp.nstr(b0,4),mp.nstr(sig*eps,4),mp.nstr(t*sqrt(v),4),
        mp.nstr(m1[0],4),mp.nstr(m1[1],4),mp.nstr(m2[0],4),mp.nstr(m2[1],6),mp.nstr(m2[2],4),mp.nstr(lay[0],4),mp.nstr(lay[1],8),mp.nstr(lay[2],4),
        mp.nstr(cur[1],6),mp.nstr(cur[-1],6),mp.nstr(-(1-w)/2,6),mp.nstr(eG[0],3),mp.nstr(eG[1],6),mp.nstr(eG[2],4),mp.nstr(eG[0]*R,3),mp.dps,time.time()-t0),flush=True)
