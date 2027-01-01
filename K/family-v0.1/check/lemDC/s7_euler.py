"""s7: 보조정리 P (오일러 좌표에서 정확한 이차형식 = 축소 이차형식 + (g(z) 성분)^2 + 지수적으로 작은 오차).
자료: tau 에서 (E, y', 0), z 에서 f_a(z) = H_a, g(z) = sd * hg (sd^2 = (rho/b) p^b), x^ 방향 미분 rho'.
즉 h' = H_a + sd hg, sqrt(p) l' = a H_a + b sd hg.  Q_정확 - [Q_red(y', H_a, rho') + hg^2] 를 본다.
오차의 눈금: del = b (k^2/p)^{b/2} (상관계수의 크기)."""
from dc_lib import *
import red,random
random.seed(5)
a=4;rho='.6';x='.45'
for b in(640,2560,10240):
    D=setup(a,rho,x,b);p,E,y,h,eps,X,rh=D['p'],D['E'],D['y'],D['h'],D['eps'],D['X'],D['rho'];sd=sqrt(rh/b*p**b)
    print('b',b,'p^(b/2)',mp.nstr(p**(mpf(b)/2),3))
    for kap in('-.25','0','.25'):
        k=p+mpf(kap)*eps;r=sqrt(p-k*k);z=(k,r);pts=[(mpf(1),mpf(0)),z];Lx=[(q,i) for q in pts for i in(-1,0,1)]
        Si=inverse(matrix([[red.cov(X,q,i,ww,j) for ww,j in Lx] for q,i in Lx]));zh=(k/sqrt(p),r/sqrt(p));xh=(r/sqrt(p),-k/sqrt(p));worst=mpf(0)
        for _ in range(40):
            yp=y*(1+mpf(random.uniform(-.3,.3)));Ha=h+eps*mpf(random.uniform(-3,3));hg=mpf(random.uniform(-3,3));rp=sqrt(eps)*mpf(random.uniform(-1,1))
            hp=Ha+sd*hg;lp=(a*Ha+b*sd*hg)/sqrt(p);d=matrix([E,yp,0,hp,lp*zh[0]+rp*xh[0],lp*zh[1]+rp*xh[1]])
            Qe=(d.T*Si*d)[0];Qr=parts(D,k,yp,Ha,rp)['Q']+hg*hg;worst=max(worst,abs(Qe-Qr)/(1+Qr))
        print('  kappa',kap,'del = b (k^2/p)^(b/2) =',mp.nstr(b*(k*k/p)**(mpf(b)/2),3),' max |Q_정확 - Q_red - hg^2|/(1+Q_red) =',mp.nstr(worst,3),flush=True)
