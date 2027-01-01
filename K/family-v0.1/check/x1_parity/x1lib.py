"""x1_parity 공통. a 짝수, b 홀수일 때 q = -p x (0<x<1) 에서 L1 의 닫힌 꼴 (PARITY.md 2절) 과 띠의 극한 함수 G (4절).
[E] 의 자료 정의는 32-energy-exponent/check/identities.py 의 data, Mix, K 를 읽기 전용으로 불러 쓴다."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'E')
from identities import Mix,data,K
from mpmath import mp,mpf,sqrt,log,log1p,expm1,exp
def setup(a,rho,b,eps,extra=60):
    """eps = 1-p. 정밀도는 p^b 의 자릿수의 두 배 + extra."""
    eps=mpf(eps);mp.dps=int(2*float(eps)*b/2.302)+extra
    eps=mpf(eps);rho=mpf(rho);p=1-eps;X=Mix(a,b,rho*a/((1-rho)*b));D=data(X,p)
    al=(1-rho)/a;Hg=(p*D['la']-a*D['h'])/(b-a);Ha=D['h']-Hg
    D.update(a=a,b=b,rho=rho,p=p,eps=eps,X=X,al=al,Hg=Hg,Ha=Ha,u2=Ha**2/(al*p**a),g2=Hg**2*b/(rho*p**b),
        Ap=(1-rho)*p**(a-1),V=(1-rho)*(a-1)*p**(a-2),v=X(2,p),B=X(2,mpf(1)),R=b*eps)
    D['n']=D['m']*sqrt(D['B']);D['em']=p*D['b0']/(b*D['t']);D['pi']=rho*p**(b-1)/D['Ap'];D['pba']=p**(b-a)
    return D
def L1(D,sg,parts=False):
    """정확한 L1(q), q = -p x, x = sqrt(1-sg), sg = 1 - (q/p)^2. a 짝수, b 홀수 전용 (PARITY.md (2.4))."""
    a,b,rho,p,al,Ha,Hg=D['a'],D['b'],D['rho'],D['p'],D['al'],D['Ha'],D['Hg'];sg=mpf(sg)
    lx=log1p(-sg)/2;x=exp(lx);xa=exp(a*lx);xb=exp(b*lx);omxb=-expm1(b*lx);omxa1=-expm1((a-1)*lx)
    pi=D['pi'];one_m=(omxa1+pi*(1+xb/x))/(1+pi);one_p=2-one_m        # 1 -+ |xi'(q)/xi'(p)|
    lg=log(sg/(one_m*one_p))/2
    mu_a=-a*xa/x*Ha/(1+xa);mu_g=b*xb/x*Hg/omxb                         # mu / s
    D2=-expm1((2*a-2)*lx)+(a-1)*xa/x**2*sg
    Va=al*p**a*a/2*D2/(1+xa)
    Bg=1+xb-(b-1)*xb/x**2*sg-b*xb*xb/x**2*sg/omxb
    Vg=rho*p**b/2*Bg
    t1=D['u2']*xa/(1+xa);t2=-D['g2']*xb/omxb;t3=-(mu_a+mu_g)**2*sg/(2*(Va+Vg))
    if parts:return lg,t1,t2,t3,Va,Vg
    return lg+t1+t2+t3
def L1def(D,sg):
    """정의 ([E] (2.1), identities.K) 로 직접."""
    p=D['p'];sg=mpf(sg);x=sqrt(1-sg)
    return K(D['X'],[[sqrt(p),mpf(0)],[-x*sqrt(p),sqrt(p)*sqrt(sg)]],[D['h'],D['h']],[D['la'],D['la']])
def Qpure(a,u2,x):
    """Q_a^u(x) (c1.tex (c1-Q))."""
    D2=1-x**(2*a-2)+(a-1)*x**(a-2)*(1-x*x);return log((1-x*x)/(1-x**(2*a-2)))/2+u2*(x**a-x**(2*a-2))/D2
def Kof(D,sg):return 4*D['Hg']/(D['p']*sg)
def G(D,Kv,em=None):
    """띠의 극한 함수 (PARITY.md (4.1)). t' = t(1+em), lam0 = 1/t + V t."""
    t,V=D['t'],D['V'];em=D['em'] if em is None else em;tp=t*(1+em);lam0=1/t+V*t
    C0=-log(mpf(D['a']-1))/2+(1+V*t*t-2*log(t)+log(D['p']/D['Ap']))/2
    return C0-log(1+Kv/(V*tp))/2-Kv*tp/2-(Kv-lam0)**2/(4*V)
def Gmax(D,em=None):
    """sup_K G: K_+ 는 K^2 + K(2Vt'-lam0) + V(1+Vt'^2-lam0 t') = 0 의 양근."""
    t,V=D['t'],D['V'];em=D['em'] if em is None else em;tp=t*(1+em);lam0=1/t+V*t
    B=2*V*tp-lam0;Cc=V*(1+V*tp*tp-lam0*tp);Kp=(-B+sqrt(B*B-4*Cc))/2
    return Kp,G(D,Kp,em)
def golden(f,lo,hi,it=80):
    g=(sqrt(mpf(5))-1)/2;c=hi-g*(hi-lo);d=lo+g*(hi-lo);fc,fd=f(c),f(d)
    for _ in range(it):
        if fc>fd:hi,d,fd=d,c,fc;c=hi-g*(hi-lo);fc=f(c)
        else:lo,c,fc=c,d,fd;d=lo+g*(hi-lo);fd=f(d)
    x=(lo+hi)/2;return x,f(x)
def eps_of_n(a,rho,b,ntar):
    """n(p) = ntar 인 가까운 가지의 eps (이분법). n 은 eps 에 대해 증가한다고 보고 [0.02, 4]/sqrt(b) 에서 찾는다."""
    f=lambda xx:setup(a,rho,b,xx/sqrt(mpf(b)),extra=30)['n']-ntar
    lo,hi=mpf('0.02'),mpf(4)
    if f(lo)>0 or f(hi)<0:return None
    for _ in range(40):
        c=(lo+hi)/2
        if f(c)<0:lo=c
        else:hi=c
    return lo/sqrt(mpf(b))
def eps_T0(a,rho,b):
    """T = 0 인 끝 (가까운 가지, n<1 쪽). T 가 xx 에 대해 증가하는 구간에서 이분법."""
    f=lambda xx:setup(a,rho,b,xx/sqrt(mpf(b)),extra=30)['T']
    e1=eps_of_n(a,rho,b,mpf(1))
    hi=e1*sqrt(mpf(b));lo=mpf('0.02')
    if f(hi)<=0:return None
    if f(lo)>0:return lo/sqrt(mpf(b))
    for _ in range(40):
        c=(lo+hi)/2
        if f(c)<0:lo=c
        else:hi=c
    return hi/sqrt(mpf(b))
