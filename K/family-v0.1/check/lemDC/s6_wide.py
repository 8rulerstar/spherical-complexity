"""s6: k 의 넓은 범위. 고정된 kappa = (k-p)/eps 에서 U1/U2 꼴 제약 (h' <= h, kappa rho' >= 0, mu >= 2 sqrt V) 아래
sup (T_red - T) 를 구해 psi(kappa) 와 견준다. kappa 가 psi 의 음의 근 kappa_* 아래로 내려가면 sup 이 양수가 됨을 본다
(그래서 k_1 은 p - kappa_a eps, kappa_a < |kappa_*| 로 잡아야 하고, U1 은 정의대로 k = k_1 한 값에서만 잰다)."""
import numpy as np
from dc_lib import *
from scipy.optimize import minimize
from mpmath import findroot
rng=np.random.default_rng(2)
def th1(x):
    x=abs(x)
    if x<=2:return x*x/4-.5
    t=2/(x+np.sqrt(x*x-4));return t*t/2-np.log(t)
def tred(F,k,yp,hp,rp):
    a,rho,b,p,E,al=F['a'],F['rho'],F['b'],F['p'],F['E'],F['al'];s=(p-k*k)/p;c=k/np.sqrt(p);sn=np.sqrt(s)
    A0=hp*p**(-a/2);A1=rp*p**(-(a-1)/2);m1=c**a*A0+c**(a-1)*sn*A1;m2=-a*c**(a-1)*sn*A0-((a-1)*c**(a-2)*s-c**a)*A1
    S11=al*(1-(1-s)**a-a*s*(1-s)**(a-1));S12=al*a*(a-1)*(1-s)**(a-1.5)*s**1.5;S22=al*a*(1-a*s*(1-s)**(a-1)-(1-s)**(a-2)*(1-a*s)**2)
    g=(yp-a*E)/(b-a);v1=E-g-m1;v2=-m2;det=S11*(S22+rho)-S12**2;q4=((S22+rho)*v1*v1-2*S12*v1*v2+S11*v2*v2)/det
    mu=a*hp/p-k*rp/(np.sqrt(p)*np.sqrt(p-k*k));xa=lambda q:(1-rho)*q**(a-1)
    Q=g*g*b/rho+hp**2/(al*p**a)+rp**2/(al*a*p**(a-1))+q4
    return 1+th1(yp/np.sqrt(F['B']))+np.log(F['B'])/2+th1(mu/np.sqrt(F['V']))+np.log(F['V'])/2+np.log((p-k*k)/(xa(p)-xa(k)**2))/2-Q/2,mu
for a,rho,x in((4,'.6','.45'),(3,'.3','.35')):
    L=lim(a,rho,x);w=L['w'];ks=findroot(lambda t:psi(w,t),-.5);print('a',a,'rho',rho,'x',x,'w',mp.nstr(w,6),'psi 의 음의 근 kappa_* =',mp.nstr(ks,6))
    for b in(2560,40960):
        D=setup(a,rho,x,b,extra=30);F={k:(float(v) if k not in('X','a','b') else v) for k,v in D.items()};print(' b',b)
        for kap in(-20,-5,-2,-1,-.6,-.4,-.3,-.2,-.1,.1,.2,.3,.4,.48):
            k=F['p']+kap*F['eps'];sg=np.sign(kap);sB,sV,se,sr=np.sqrt(F['B']),np.sqrt(F['V']),F['eps'],np.sqrt(F['eps']*F['va'])
            if F['p']-k*k<=0:continue
            W=lambda z:(k,F['y']+sB*z[0],F['h']+se*z[1],sr*z[2]);val=lambda z:tred(F,*W(z))[0]-F['T']
            con=[lambda z:-z[1],lambda z:sg*z[2],lambda z:tred(F,*W(z))[1]/sV-2];best=-1e9;arg=None
            for i in range(8):
                z0=np.zeros(3) if i==0 else rng.normal(size=3)*rng.choice([.3,3]);z0[1]=-abs(z0[1]);z0[2]=sg*abs(z0[2])
                q=minimize(lambda z:-val(z),z0,method='SLSQP',constraints=[dict(type='ineq',fun=c) for c in con],options=dict(maxiter=500,ftol=1e-14))
                if np.isfinite(q.fun) and all(c(q.x)>=-1e-8 for c in con) and -q.fun>best:best=-q.fun;arg=q.x
            print('   kappa %+6.2f (k = %.5f): sup T_red - T = %+.5e, psi = %+.5e, 위치 (dY, eta, r) = (%+.3f, %+.3f, %+.3f)'%(kap,k,best,float(psi(w,mpf(kap))),*arg),flush=True)
