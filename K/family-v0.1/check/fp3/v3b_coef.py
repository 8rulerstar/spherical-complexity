"""v3b: (i) kappa_a 의 표 (식 (5.8)): w_a, kappa* = (1-w)/(2w), kappa_a = min(1/4, kappa*), psi(-kappa_a), psi(1/5), psi 의 음의 근.
(ii) 심사 지적 (a=5, rho=.1, b=40960): Psi_eps(-.2) > 0 은 오차 C eps 의 C 가 큰 탓. C 의 주요항 (식 (5.9)): c1(kappa) = nu (1 + 2 w kappa)^2/(2 rho t0^2).
(iii) 같은 점에서 축소 모형의 실제 sup (SLSQP, float) 은 음수."""
import numpy as np
from lib3 import *
from scipy.optimize import minimize
mp.dps=40
def nroot(w,ks):
    lo,hi=ks,ks*2
    while psi(w,-hi)<0:hi*=2
    for _ in range(100):
        c=(lo+hi)/2
        if psi(w,-c)<0:lo=c
        else:hi=c
    return -lo
print('(i) a: w_a, kappa*, kappa_a, psi(-kappa_a), psi(+1/5), psi 의 음의 근, kappa_0 = (sqrt(2/(1+w))-1)/2')
for a in(3,4,5,6,8,10,20,50,100):
    w=ua(a)*(a-1);ks=(1-w)/(2*w);ka=min(mpf(1)/4,ks);root=nroot(w,ks)
    print('  a',a,'w',mp.nstr(w,6),'kappa*',mp.nstr(ks,5),'kappa_a',mp.nstr(ka,5),'psi(-kappa_a)',mp.nstr(psi(w,-ka),5),'psi(1/5)',mp.nstr(psi(w,mpf(1)/5),5),'근',mp.nstr(root,5),'kappa_0',mp.nstr((sqrt(2/(1+w))-1)/2,4))
print('(ii) (Psi_eps - psi)/eps 와 c1(kappa) = nu (1+2 w kappa)^2/(2 rho t0^2)')
for a,rho in((5,'.1'),(5,'.2'),(3,'.5'),(4,'.6'),(8,'.8'),(3,'.05'),(20,'.5')):
    L=lim0(a,rho);w,t0=L['w'],L['t0'];out=[]
    for b in(40960,10**8):
        D=setup_eps(a,rho,b,eps_for(a,rho,b,.85,'n'),setdps=False)
        for kap in(mpf('-.25'),mpf('-.2'),mpf('.2')):
            P=dual(D,D['p']+kap*D['eps'])[0];nu=1-2*kap;c1=nu*(1+2*w*kap)**2/(2*mpf(rho)*t0**2)
            out.append('b=%.0e kap=%s: Psi=%s 측정 %s, c1 %s'%(b,mp.nstr(kap,3),mp.nstr(P,3),mp.nstr((P-psi(w,kap))/D['eps'],4),mp.nstr(c1,4)))
    print('  a',a,'rho',rho,'|',' | '.join(out))
print('(iii) a=5, rho=.1, b=40960, n=.85: 축소 모형의 실제 sup (kappa = -.2, -.25)')
D=setup_eps(5,'.1',40960,eps_for(5,'.1',40960,.85,'n'),setdps=False);L=lim0(5,'.1');w=L['w']
F={k:(float(v) if k not in('X','a','b') else v) for k,v in D.items()}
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
    return 1+th1(yp/np.sqrt(F['B']))+np.log(F['B'])/2+th1(mu/np.sqrt(F['V']))+np.log(F['V'])/2+np.log((p-k*k)/(xa(p)-xa(k)**2))/2-Q/2,mu,(v2-S12*v1/S11)**2/(rho+S22-S12**2/S11)/2
rng=np.random.default_rng(2)
for kap in(-.2,-.25):
    k=F['p']+kap*F['eps'];sB,sV,se,sr=np.sqrt(F['B']),np.sqrt(F['V']),F['eps'],np.sqrt(F['eps']*F['va'])
    Wv=lambda z:(k,F['y']+sB*z[0],F['h']+se*z[1],sr*z[2]);val=lambda z:tred(F,*Wv(z))[0]-F['T']
    con=[lambda z:-z[1],lambda z:-z[2],lambda z:tred(F,*Wv(z))[1]/sV-2];best=-9;arg=None
    for i in range(10):
        z0=np.zeros(3) if i==0 else rng.normal(size=3)*.3;z0[1]=-abs(z0[1]);z0[2]=-abs(z0[2])
        q=minimize(lambda z:-val(z),z0,method='SLSQP',constraints=[dict(type='ineq',fun=c) for c in con],options=dict(maxiter=500,ftol=1e-15))
        if np.isfinite(q.fun) and all(c(q.x)>=-1e-9 for c in con) and -q.fun>best:best=-q.fun;arg=q.x
    chk=Tred(D,*[mpf(float(t)) for t in Wv(arg)])-D['T'];P=dual(D,D['p']+mpf(kap)*D['eps'])[0];sch=tred(F,*Wv(arg))[2]
    print('  kappa',kap,': 실제 sup =',mp.nstr(chk,6),'at (dY, eta, r) =',np.round(arg,4),'| psi =',mp.nstr(psi(w,mpf(kap)),6),'| Psi_eps =',mp.nstr(P,6),'| Psi_eps - sup =',mp.nstr(P-chk,5),'| 최대점에서 버린 슈어 항 =','%.5e'%sch,'| c1 eps =',mp.nstr((1-2*mpf(kap))*(1+2*w*mpf(kap))**2/(2*D['rho']*L['t0']**2)*D['eps'],5))
