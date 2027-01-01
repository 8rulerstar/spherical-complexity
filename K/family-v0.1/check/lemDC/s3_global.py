"""s3: 보조정리 G (전역 쌍대 상계, DC.md 3절). 고정된 kappa 에서
   sup { T_red - T : y' 실수, h' <= h, kappa rho' >= 0, mu >= 2 sqrt V } <= Psi_eps(kappa) = psi(kappa) + O(eps).
(i) Psi_eps 와 psi 의 차 / eps, 부호 조건 C_h > 0, kappa C_rho < 0.
(ii) 제약 집합에서 T_red 의 최대 (오목 함수라 국소 최대 = 전역 최대. SLSQP, 여러 출발점) 와 그 위치.
(iii) 멀리 떨어진 무작위 점 (h' 가 O(1) 아래, |y'| < 2 sqrt B, 큰 rho') 에서 상계 위반이 없는지."""
import numpy as np
from dc_lib import *
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def fl(D):
    return {k:(float(v) if k not in('X','a','b') else v) for k,v in D.items()}
def th1(x):
    x=abs(x)
    if x<=2:return x*x/4-.5
    t=2/(x+np.sqrt(x*x-4));return t*t/2-np.log(t)
def tred(F,k,yp,hp,rp):      # float 판 (dc_lib.parts 와 같은 식)
    a,rho,b,p,E,al=F['a'],F['rho'],F['b'],F['p'],F['E'],F['al'];s=(p-k*k)/p;c=k/np.sqrt(p);sn=np.sqrt(s)
    A0=hp*p**(-a/2);A1=rp*p**(-(a-1)/2);m1=c**a*A0+c**(a-1)*sn*A1;m2=-a*c**(a-1)*sn*A0-((a-1)*c**(a-2)*s-c**a)*A1
    S11=al*(1-(1-s)**a-a*s*(1-s)**(a-1));S12=al*a*(a-1)*(1-s)**(a-1.5)*s**1.5;S22=al*a*(1-a*s*(1-s)**(a-1)-(1-s)**(a-2)*(1-a*s)**2)
    g=(yp-a*E)/(b-a);v1=E-g-m1;v2=-m2;det=S11*(S22+rho)-S12**2;q4=((S22+rho)*v1*v1-2*S12*v1*v2+S11*v2*v2)/det
    mu=a*hp/p-k*rp/(np.sqrt(p)*np.sqrt(p-k*k));xa=lambda q:(1-rho)*q**(a-1)
    Q=g*g*b/rho+hp**2/(al*p**a)+rp**2/(al*a*p**(a-1))+q4
    return 1+th1(yp/np.sqrt(F['B']))+np.log(F['B'])/2+th1(mu/np.sqrt(F['V']))+np.log(F['V'])/2+np.log((p-k*k)/(xa(p)-xa(k)**2))/2-Q/2,mu
for a,rho,x in((4,'.6','.45'),(3,'.3','.35'),(8,'.8','.4')):
    L=lim(a,rho,x);w=L['w'];print('a',a,'rho',rho,'x',x,'w',mp.nstr(w,6),'n0',mp.nstr(L['n'],5))
    for b in(2560,40960):
        D=setup(a,rho,x,b,extra=30);F=fl(D);eps=D['eps'];print(' b',b,'eps',mp.nstr(eps,4),'T',mp.nstr(D['T'],6))
        print('  (i)  kappa: (Psi_eps - psi)/eps, C_h*eps, C_rho*sqrt(eps):',end=' ')
        for kap in('-.45','-.3','-.2','-.1','-.02','.02','.1','.2','.3','.45'):
            P,Ch,Cr=dual(D,D['p']+mpf(kap)*eps);print('%s: %s, %s, %s;'%(kap,mp.nstr((P-psi(w,mpf(kap)))/eps,3),mp.nstr(Ch*eps,3),mp.nstr(Cr*sqrt(eps),3)),end=' ')
        print()
        for kap in(-.2,.2):
            k=F['p']+kap*F['eps'];sg=np.sign(kap);P=float(dual(D,D['p']+mpf(kap)*eps)[0]);sB,sV,se,sr=np.sqrt(F['B']),np.sqrt(F['V']),F['eps'],np.sqrt(F['eps']*F['va'])
            W=lambda z:(k,F['y']+sB*z[0],F['h']+se*z[1],sr*z[2])
            val=lambda z:tred(F,*W(z))[0]-F['T'];con=[lambda z:-z[1],lambda z:sg*z[2],lambda z:tred(F,*W(z))[1]/sV-2]
            best=-9;arg=None
            for i in range(12):
                z0=np.zeros(3) if i==0 else rng.normal(size=3)*rng.choice([.3,3,30]);z0[1]=-abs(z0[1]);z0[2]=sg*abs(z0[2])
                q=minimize(lambda z:-val(z),z0,method='SLSQP',constraints=[dict(type='ineq',fun=c) for c in con],options=dict(maxiter=500,ftol=1e-14))
                if np.isfinite(q.fun) and all(c(q.x)>=-1e-8 for c in con) and -q.fun>best:best=-q.fun;arg=q.x
            chk=Tred(D,*[mpf(float(t)) for t in W(arg)])-D['T']
            print('  (ii) kappa %+.1f: 최대 T_red - T = %+.6e (mp 재계산 %s), 위치 (dY, eta, r) = (%+.4f, %+.4f, %+.4f), Psi_eps = %+.6e, psi = %+.6e, 여유 %+.2e'%(kap,best,mp.nstr(chk,8),arg[0],arg[1],arg[2],P,float(psi(w,mpf(kap))),P-best))
            worst=-1e9;cnt=0
            for i in range(20000):
                sc=rng.choice([1,10,100,1000]);z=np.array([rng.normal()*rng.choice([1,10,sB]),-abs(rng.normal())*sc*rng.choice([1,1/se]),sg*abs(rng.normal())*sc])
                t,mu=tred(F,*W(z))
                if mu<2*sV:continue
                cnt+=1;worst=max(worst,t-F['T']-P)
            print('  (iii) 무작위 %d 점 (h - h\' 최대 ~1e3, |rho\'| 최대 ~1e3 sqrt(eps v_a), y\' 는 |y\'| < 2 sqrt B 포함): max (T_red - T - Psi_eps) = %+.3e'%(cnt,worst),flush=True)
