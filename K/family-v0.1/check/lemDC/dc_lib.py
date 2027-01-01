"""lemDC 공통. 축소 쌍 지수 T_red 의 닫힌 꼴 (DC.md 1절), 극한 Phi_0, 쌍대 상계 Psi_eps (3절).
33-family 의 fam.py, red.py 와 32-energy-exponent/check/identities.py 를 읽기 전용으로 불러 쓴다."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R=_ROOT
sys.path.insert(0,R+'E');sys.path.insert(0,R)
from identities import Mix,data
from mpmath import mp,mpf,sqrt,log,matrix,inverse
def mix(a,rho,b):
    rho=mpf(rho);return Mix(a,b,rho*a/((1-rho)*b))
def Th1(x):
    x=abs(x)
    if x<=2:return x*x/4-mpf(1)/2
    t=2/(x+sqrt(x*x-4));return t*t/2-log(t)
def Th(V,x):return Th1(x/sqrt(V))+log(V)/2
def dTh(V,x):   # Theta_V'(x), x>=2 sqrt V
    return 2/(x+sqrt(x*x-4*V))
def setup(a,rho,x,b,extra=60):
    """자료 한 벌. eps = x/sqrt(b)."""
    x=mpf(x);mp.dps=int(float(x)*b**.5/2.3)*2+extra
    X=mix(a,rho,b);eps=x/sqrt(mpf(b));p=1-eps;D=data(X,p);rho=mpf(rho)
    D.update(a=a,rho=rho,b=b,x=x,eps=eps,p=p,X=X,al=(1-rho)/a,B=X(2,mpf(1)),v=X(2,p),va=(1-rho)*(a-1),V=(1-rho)*(a-1)*p**(a-2))
    D['n']=D['m']*sqrt(D['B']);D['w']=D['t']**2*D['v'];return D
def sig(a,al,s):
    """Sig 의 닫힌 꼴 (1.2): Sig11 = s^2 s11, Sig12 = s^{3/2} s12, Sig22 = s s22."""
    S11=al*(1-(1-s)**a-a*s*(1-s)**(a-1));S12=al*a*(a-1)*(1-s)**(a-mpf(3)/2)*s**mpf('1.5')
    S22=al*a*(1-a*s*(1-s)**(a-1)-(1-s)**(a-2)*(1-a*s)**2);return S11,S12,S22
def parts(D,k,yp,hp,rp):
    """T_red 의 조각들 (닫힌 꼴). 돌려주는 것: dict."""
    a,rho,b,p,E,al=D['a'],D['rho'],D['b'],D['p'],D['E'],D['al'];s=(p-k*k)/p;c=k/sqrt(p);sn=sqrt(s)
    A0=hp*p**(-mpf(a)/2);A1=rp*p**(-mpf(a-1)/2)
    m1=c**a*A0+c**(a-1)*sn*A1;m2=-a*c**(a-1)*sn*A0-((a-1)*c**(a-2)*s-c**a)*A1
    S11,S12,S22=sig(a,al,s);g=(yp-a*E)/(b-a);F=E-g;v1=F-m1;v2=-m2
    det=S11*(S22+rho)-S12**2;q4=((S22+rho)*v1*v1-2*S12*v1*v2+S11*v2*v2)/det
    lam=a*hp/p;mu=lam-k*rp/(sqrt(p)*sqrt(p-k*k));xa=lambda q:(1-rho)*q**(a-1)
    return dict(m1=m1,m2=m2,S11=S11,S12=S12,S22=S22,g=g,v1=v1,v2=v2,q4=q4,mu=mu,
        vol=log((p-k*k)/(xa(p)-xa(k)**2))/2,Q=g*g*b/rho+hp**2/(al*p**a)+rp**2/(al*a*p**(a-1))+q4)
def Tred(D,k,yp,hp,rp):
    P=parts(D,k,yp,hp,rp);return 1+Th(D['B'],yp)+Th(D['V'],P['mu'])+P['vol']-P['Q']/2
def scaled(D,kap,Yp,eta,r):
    """축척 변수 -> (k, y', h', rho')."""
    return D['p']+kap*D['eps'],sqrt(D['B'])*Yp,D['h']+D['eps']*eta,sqrt(D['eps']*D['va'])*r
def Phi(D,kap,Yp,eta,r):return Tred(D,*scaled(D,kap,Yp,eta,r))-D['T']
def lim(a,rho,x):
    """극한 상수 u_a, w, t0, n0, v_a."""
    rho=mpf(rho);x=mpf(x);th=mpf(1)/a;F=lambda u:-log(u)-(1-u)-th*(1-u)**2/u;lo,hi=mpf(10)**-12,th/(1-th)
    for _ in range(200):
        c=(lo+hi)/2
        if F(c)<0:lo=c
        else:hi=c
    u=lo;w=u*(a-1);t0=sqrt(u/(1-rho));return dict(u=u,w=w,t0=t0,n=x/(t0*sqrt(rho)),va=(1-rho)*(a-1))
def Phi0(L,kap,Yp,eta,r):
    w,n,vt=L['w'],L['n'],L['va']*L['t0'];nu=1-2*kap;Y0=n+1/n;L0=sqrt(w)+1/sqrt(w);g=lambda Y:Th1(Y)-Y*Y/2
    br=mpf(1)/2-(Yp-Y0)/(w*n)-(1+w)*kap/w-r*sqrt(nu/w)-eta/vt
    return log(nu)/2+g(Yp)-g(Y0)+Th1(L0-r/sqrt(nu))-Th1(L0)+w/4-w*br*br/nu**2
def psi(w,kap):return log(1-2*kap)/2+kap+w*kap*kap
def dual(D,k):
    """쌍대 상계 (3.3): 모든 (y',h',rho') (h'<=h, kappa rho'>=0, mu>=2 sqrt V) 에서 T_red - T <= Psi.
    돌려주는 것: Psi, C_h (>=0 이어야), C_rho (kappa 와 부호가 반대여야)."""
    a,rho,b,p,E,al,B,V,y,h,m=D['a'],D['rho'],D['b'],D['p'],D['E'],D['al'],D['B'],D['V'],D['y'],D['h'],D['m']
    s=(p-k*k)/p;S11=sig(a,al,s)[0];g0=(y-a*E)/(b-a);ch=(k/p)**a;cr=(k/p)**(a-1)*sqrt(s);cmu=k/(sqrt(p)*sqrt(p-k*k))
    mus=a*h/p;tau=dTh(V,mus);xa=lambda q:(1-rho)*q**(a-1)
    my=dTh(B,y)                     # Theta_B'(y) (= m)
    Ly=my-g0*b/(rho*(b-a));Lh=tau*a/p-h/(al*p**a);Lr=-tau*cmu;gam=-Ly*(b-a);v10=E-g0-ch*h
    C0=1+Th(B,y)+Th(V,mus)+log((p-k*k)/(xa(p)-xa(k)**2))/2-(g0*g0*b/rho+h*h/(al*p**a))/2
    return C0-gam*v10+gam*gam*S11/2-D['T'],Lh+gam*ch,Lr+gam*cr
