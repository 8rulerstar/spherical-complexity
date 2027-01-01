"""v6: 보조정리 D1' (새 축척 sigma = (Y' - Y_n)/n). 식 (3.1)-(3.4).
Phi_eps(kappa, sigma, eta, r) = T_red(E, sqrt(B)(Y_n + n sigma), p + kappa eps, h + eps eta, sqrt(eps v_a) r) - T,
Phi_0^(n) = (1/2) log nu + g(Y_n + n sigma) - g(Y_n) + Th_1(L0 - r/sqrt nu) - Th_1(L0) + w/4 - (w/nu^2)[1/2 - sigma/w - (1+w) kappa/w - r sqrt(nu/w) - eta/(v_a t0)]^2.
값과 2계 차분 (kappa, sigma, eta, r 방향) 의 차에 R 을 곱한 것, eps 로 나눈 것. n 은 T = 0 점 (작은 n) 과 .9.
옛 축척 (Y' - Y_0 고정) 과의 비교: 같은 dY = .5 가 sigma = dY/n 로는 n -> 0 에서 커진다 (대괄호가 dY/(w n) 에 의존)."""
from lib3 import *
mp.dps=50
def Phi(D,kap,sg,eta,r):
    n=D['n'];Yn=n+1/n;return Tred(D,D['p']+kap*D['eps'],sqrt(D['B'])*(Yn+n*sg),D['h']+D['eps']*eta,sqrt(D['eps']*D['va'])*r)-D['T']
def Phi0(L,n,kap,sg,eta,r):
    w,vt=L['w'],L['va']*L['t0'];nu=1-2*kap;Yn=n+1/n;L0=L['L0'];g=lambda Y:Th1(Y)-Y*Y/2
    br=mpf(1)/2-sg/w-(1+w)*kap/w-r*sqrt(nu/w)-eta/vt
    return log(nu)/2+g(Yn+n*sg)-g(Yn)+Th1(L0-r/sqrt(nu))-Th1(L0)+w/4-w*br*br/nu**2
pts=[(0,0,0,0),('-.2','.3','-.4','-.3'),('.15','-.5','-1','.1'),('-.25','1','-2','-.5'),('.2','-1','0','.2'),('0','2','-3','0')]
for a,rho in((3,'.5'),(5,'.1')):
    L=lim0(a,rho)
    for b,tgt,what in((40960,0,'T'),(10**7,0,'T'),(10**9,0,'T'),(10**7,.9,'n')):
        D=setup_eps(a,rho,b,eps_for(a,rho,b,tgt,what),setdps=False);n,R,eps=D['n'],D['R'],D['eps'];mx=0;mx2=0;h=mpf(10)**-8
        for pt in pts:
            z=[mpf(t) for t in pt];f=lambda z:Phi(D,*z)-Phi0(L,n,*z);mx=max(mx,abs(f(z)))
            for i in range(4):
                e=[mpf(0)]*4;e[i]=h;zp=[u+v for u,v in zip(z,e)];zm=[u-v for u,v in zip(z,e)];mx2=max(mx2,abs((f(zp)-2*f(z)+f(zm))/h**2))
        print('a',a,'rho',rho,'b %.0e'%b,'n',mp.nstr(n,4),'R',mp.nstr(R,4),'| max|Phi_eps - Phi_0| x R =',mp.nstr(mx*R,4),'(/eps',mp.nstr(mx/eps,4),') | 2계 차분의 차 x R =',mp.nstr(mx2*R,4),'(/eps',mp.nstr(mx2/eps,4),')',flush=True)
# 옛 축척과의 비교: 대괄호 안의 Y' 계수
print("옛 축척: Phi_0 의 Y' 방향 2계 미분 (기준점) = -1/(1-n^2) - 2/(w n^2 nu^2): n -> 0 에서 발산. sigma 축척: -n^2/(1-n^2) - 2/(w nu^2): 유계.")
for n in('.9','.5','.3','.1'):
    n=mpf(n);w=lim0(3,'.5')['w'];print('  n',n,"옛:",mp.nstr(-1/(1-n*n)-2/(w*n*n),5),'새:',mp.nstr(-n*n/(1-n*n)-2/w,5))
