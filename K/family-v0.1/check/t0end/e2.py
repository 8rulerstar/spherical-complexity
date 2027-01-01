"""(C2) 오차를 정확한 T 로 다시 쓴 꼴: L2 대 Gx(c) := lam(r; n) - T + beta(c)  (= G + (T_lim - T), T_lim = (1/2) log R + C(n) - w/4).
그리고 끝값 L2(q -> 1) 대 -om(n) - T, om(n) = 1/(4n^2) + log n - n^2/4.  인자: a rho b 점목록"""
import sys
from tc import *
a=int(sys.argv[1]);rho=sys.argv[2];b=int(sys.argv[3]);X=mix(a,rho,b)
for tag in sys.argv[4].split(','):
    eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:]);setdps(b,eps,90,1);p=1-eps;D=data(X,p);h,la,E,y,T=D['h'],D['la'],D['E'],D['y'],D['T']
    B=X(2,mpf(1));v=X(2,p);n=D['m']*sqrt(B);w=D['t']**2*v;R=b*eps;one=K(X,[[sqrt(p)]],[h],[la])
    L2f=lambda c:K(X,triple(p+eps*c,p),[h,E,E],[la,y,y])-2*T+one
    Tl=log(R)/2-mpf(1)/2-1/(2*n*n)-log(n)-w/4;om=1/(4*n*n)+log(n)-n*n/4
    cs=[mpf(s) for s in '-.99 -.9 -.6 -.3 .3 .6 .9 .99'.split()]+[1-mpf(s)/R for s in '1e-8 1e-3 .1 .5 1 2 4 8'.split() if mpf(s)<R/3]
    eG=eX=mpf(0);wc=None
    for c in cs:
        v_=L2f(c);g=G(c,w,R,n);gx=g+Tl-T
        eG=max(eG,abs(v_-g))
        if abs(v_-gx)>eX:eX=abs(v_-gx);wc=(c,(1-c)*R)
    end=L2f(1-mpf('1e-8')/R)
    print('a %d rho %s b %d %s n %s R %s eps %s | T - T_lim %s (x R = %s) | max|L2-G| %s (x R %s) | max|L2-Gx| %s (/eps %s, x R %s; c %s r %s) | L2(r=1e-8) %s, -om(n) - T = %s, 차 %s'%(a,rho,b,tag,mp.nstr(n,4),mp.nstr(R,4),mp.nstr(eps,3),mp.nstr(T-Tl,4),mp.nstr((T-Tl)*R,4),mp.nstr(eG,3),mp.nstr(eG*R,3),mp.nstr(eX,3),mp.nstr(eX/eps,3),mp.nstr(eX*R,3),mp.nstr(wc[0],5),mp.nstr(wc[1],3),mp.nstr(end,8),mp.nstr(-om-T,8),mp.nstr(end+om+T,2)),flush=True)
