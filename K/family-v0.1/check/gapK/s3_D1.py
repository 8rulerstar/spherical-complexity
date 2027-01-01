"""s3: 보조정리 D1' (K.md 5절). (i) 정확한 분해 Phi_eps = [Th1(Y_n+n sig) - Th1(Y_n)] + Th1(G) + F(변수; c) 의 잔차,
(ii) 계수 벡터 c - c_0 (x R), (iii) |Phi_eps - Phi_0^(n)| x R, (iv) 1, 2계 편미분의 차 x R (가장자리에서 먼 고정 네 점), (v) C_T 의 닫힌 꼴 잔차."""
from klib import *
import random,itertools
random.seed(3)
def Fc(c,a,rho,kap,sg,eta,r):
    """F 와 G (K.md (5.3), (5.4)). c = (eps, n2, gB, nepsE, cs, D0, h, CT)."""
    eps,n2,gB,nE,cs,D0,h,CT=c;al=(1-rho)/a;va=(1-rho)*(a-1);p=1-eps;k=p+kap*eps;nue=1-2*kap-eps*(1-kap)**2;s=eps*nue/p
    kp=1+kap*eps/p
    v1e=D0-cs*sg-(h*(kp**a-1)/eps if eps!=0 else h*a*kap)-kp**a*eta-kp**(a-1)*sqrt(nue*va/p)*r
    a1=v1e*p/nue;cc=k/sqrt(p);a2=a*cc**(a-1)*p**(-mpf(a)/2)*(h+eps*eta)+((a-1)*cc**(a-2)*s-cc**a)*sqrt(va*p/nue)*p**(-mpf(a-1)/2)*r
    if s!=0:
        s11=al*(1-(1-s)**a-a*s*(1-s)**(a-1))/s**2;s22=al*a*(1-a*s*(1-s)**(a-1)-(1-s)**(a-2)*(1-a*s)**2)/s
    else:s11=va/2;s22=2*va
    s12=al*a*(a-1)*(1-s)**(a-mpf(3)/2)
    q4=((rho+s*s22)*a1*a1-2*s*s12*a1*a2+s*s11*a2*a2)/(s11*(rho+s*s22)-s*s12**2)
    A=lambda q:(1-rho)*q**(a-1)
    F=(CT-gB*((1+n2-nE)*sg+n2*sg*sg/2)+log(nue)/2+mpf(a-2)/2*log(p)-log((A(p)-A(k)**2)/((1-rho)*rho))/2
       -(h+eps*eta)**2/(2*al*p**a)-eps*(a-1)*r*r*p**(1-a)/2-q4/2)
    G=(a*(h+eps*eta)/p-cc*sqrt(va/nue)*r)/sqrt(va*p**(a-2));return F,G
for a,rho in CASES:
    L=lim0(a,rho);w,t0,va=L['w'],L['t0'],L['va'];rh=mpf(rho)
    for b,tg,wh in PTS:
        D=setup(a,rho,b,tg,wh,extra=60);eps,R,B,n=D['eps'],D['R'],D['B'],D['n'];Q=base(D);Yn=n+1/n;epsE=a*D['E']/sqrt(B)
        CT=1+Th1(Yn)+log(B)/2-Q['gB']/2*(Yn-epsE)**2+log(eps)/2-D['T']+log(va/((1-rh)*rh))/2
        c=[eps,n*n,Q['gB'],Q['nepsE'],Q['cs'],Q['D0'],D['h'],CT];c0=[mpf(0),n*n,mpf(1),mpf(0),1/t0,va*t0/2,L['h0'],mpf(1)/2+w/4+log(mpf(a-1))/2]
        dc=[abs(x-y)*R for x,y in zip(c,c0)]
        def PhiE(kap,sg,eta,r):
            k=D['p']+kap*eps;return Tred(D,k,sqrt(B)*(Yn+n*sg),D['h']+eps*eta,sqrt(eps*va)*r)-D['T']
        def split(cv_,kap,sg,eta,r):
            F,G=Fc(cv_,a,rh,kap,sg,eta,r);return Th1(Yn+n*sg)-Th1(Yn)+Th1(G)+F,G
        def Phi0n(kap,sg,eta,r):
            nu=1-2*kap;g=lambda Y:Th1(Y)-Y*Y/2;L0=L['L0'];br=mpf(1)/2-sg/w-(1+w)*kap/w-r*sqrt(nu/w)-eta/(va*t0)
            return log(nu)/2+g(Yn+n*sg)-g(Yn)+Th1(L0-r/sqrt(nu))-Th1(L0)+w/4-w*br*br/nu**2
        res=0;r0=0;dv=0;dd=[0,0];npt=0
        FIX=[[mpf(v) for v in q] for q in (('-.2','.5','-1','-.3'),('.15','-1','2','-.4'),('0','0','0','-.25'),('.3','1.5','-2','-.5'))]
        for it in range(14):
            x=FIX[it] if it<4 else [mpf(random.uniform(-.4,.4)),mpf(random.uniform(-2,2)),mpf(random.uniform(-3,3)),mpf(random.uniform(-.5,.5))]
            e1,G=split(c,*x);e0,G0=split(c0,*x);ex=PhiE(*x);res=max(res,abs(e1-ex)/(1+abs(ex)));r0=max(r0,abs(e0-Phi0n(*x)));dv=max(dv,abs(ex-Phi0n(*x))*R)
            if it<4:
                npt+=1;h=mpf(10)**-8;f=lambda *y:PhiE(*y)-Phi0n(*y);f0=f(*x)
                for i in range(4):
                    ei=[h*(j==i) for j in range(4)];xp=[u+v for u,v in zip(x,ei)];xm=[u-v for u,v in zip(x,ei)]
                    dd[0]=max(dd[0],abs(f(*xp)-f(*xm))/(2*h)*R);dd[1]=max(dd[1],abs(f(*xp)+f(*xm)-2*f0)/h**2*R)
                    for j in range(i):
                        ej=[h*(l==j) for l in range(4)];pp=[u+v+z for u,v,z in zip(x,ei,ej)];pm=[u+v-z for u,v,z in zip(x,ei,ej)];mp_=[u-v+z for u,v,z in zip(x,ei,ej)];mm=[u-v-z for u,v,z in zip(x,ei,ej)]
                        dd[1]=max(dd[1],abs(f(*pp)-f(*pm)-f(*mp_)+f(*mm))/(4*h*h)*R)
        print(a,rho,b,'n',mp.nstr(n,3),'R',mp.nstr(R,4),'| (i) 분해 잔차',mp.nstr(res,2),'F(c_0) 대 Phi_0^(n)',mp.nstr(r0,2),'| (ii) |c-c_0| R: eps',mp.nstr(dc[0],3),'gB',mp.nstr(dc[2],3),'n eps_E',mp.nstr(dc[3],3),'c_sig',mp.nstr(dc[4],3),'Delta_0',mp.nstr(dc[5],3),'h',mp.nstr(dc[6],3),'C_T',mp.nstr(dc[7],3),
              '| (iii) max|Phi_eps-Phi_0| R',mp.nstr(dv,3),'| (iv) 고정 네 점 (G_0 >= 2.2) 의 1계, 2계 차 x R',mp.nstr(dd[0],3),mp.nstr(dd[1],3),flush=True)
