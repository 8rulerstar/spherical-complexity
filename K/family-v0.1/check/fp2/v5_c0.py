"""5절 검증: c = 0 근처.
(i) 정확한 접점: L2(p), L2'(p) (닫힌 꼴 (1.9) 로, 미분은 중심 차분 h = 1e-20).  기대: 0 (정밀도 한계).
(ii) 복소 원 |c| = 1/2 (48점): ||S0^{-1}|| [(5.2)], ||E||/sqrt(eps), R max|L2red - B| [(5.3)], max|L2 - L2red|/(b(1+N^2) e^{-R/2}) [(5.4)].
(iii) 실수 c = -.25, -.1, 0, .1, .25 에서 2계 미분 (중심 차분 h = 1e-12): R (L2'' - B''), (L2'' - B'')/eps, 그리고 L2'' + (1-w) [(5.6)].
(iv) |c| <= 1/4 격자에서 L2(c)/c^2 의 최대와 -(1-w)/2."""
import sys,time
from p2lib import *
from tc import near_eps
PTS=[(3,'.5',40960,'T0'),(3,'.5',655360,'T0'),(3,'.5',655360,'n.95'),(4,'.6',40960,'T0'),(4,'.6',655360,'n.5'),(5,'.2',655360,'T0'),(8,'.8',40960,'n.8'),(8,'.8',655360,'T0')]
t0=time.time()
for a,rho,b,tag in PTS:
    X=mix(a,rho,b);mp.dps=40;eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:]);D=setup_eps(a,rho,b,eps,extra=110);R,n,p,w=D['R'],D['n'],D['p'],D['w'];N=n+1/n
    f=lambda c:L2closed(D,c,'ex');hh=mpf(10)**-20
    L0=f(mpf(0));L1=(f(hh)-f(-hh))/(2*hh)
    mS=mpf(0);mE=mpf(0);m1=mpf(0);m2=mpf(0)
    for k in range(48):
        c=exp(mpc(0,2*pi*k/48))/2;q=p+eps*c;vl,Q0,Qt,S,v,S0,v0=L2red(D,q,parts=True);St,vt,dg=scale4(D,c,S,v);Sr=S0ref(D,c,S)
        mS=max(mS,opn(inverse(Sr)));mE=max(mE,opn(St-Sr)/sqrt(eps));lr=vl+Q0-Qt;m1=max(m1,R*abs(lr-Bfun(c,w)));m2=max(m2,abs(f(c)-lr)/(b*(1+N*N)*exp(-R/2)))
    h2=mpf(10)**-12;out=[]
    for c in('-.25','-.1','0','.1','.25'):
        c=mpf(c);d2=(f(c+h2)-2*f(c)+f(c-h2))/h2**2;B2=-(1+c*c)/(1-c*c)**2+w*(1-3*c*c)/(1+c*c)**3
        out.append('c %s: R(L2pp-Bpp) %s, /eps %s, L2pp+(1-w) %s'%(nstr(c,3),nstr(R*(d2-B2),3),nstr((d2-B2)/eps,3),nstr(d2+1-w,3)))
    mq=max(f(mpf(s)*sg)/mpf(s)**2 for s in('.001','.01','.05','.1','.15','.2','.25') for sg in(1,-1))
    print('a %d rho %s b %d %s R %s n %s w %s | (i) L2(p) %s L2p(p) %s | (ii) ||S0^-1|| %s ||E||/sqrt(eps) %s R max|L2red-B| %s max|L2-L2red|/(b(1+N^2)e^(-R/2)) %s | (iii) %s | (iv) max L2/c^2 %s, -(1-w)/2 %s | %.0fs'%(
        a,rho,b,tag,nstr(R,5),nstr(n,4),nstr(w,4),nstr(L0,3),nstr(L1,3),nstr(mS,3),nstr(mE,3),nstr(m1,3),nstr(m2,3),' ; '.join(out),nstr(mq,5),nstr(-(1-w)/2,5),time.time()-t0),flush=True)
