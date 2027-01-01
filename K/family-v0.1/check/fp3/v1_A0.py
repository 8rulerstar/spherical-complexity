"""v1: 보조정리 A0 (가둠). 식 (1.2)-(1.7).
(1.2) beta (E-h) = ((t-m)/eps) [ t D1 + m D2 ],  D1 = (X1-X)/eps - xi'(p) >= rho d,  D2 = 1 - (X1-X)/eps >= 0,
      d = (1-p^b)/(b eps) - p^(b-1) >= min(R, 1/R)/7.
(1.4) n <= 1 이면 T <= (1/2) log(t/m) - t^2 rho d/(4 eps)   (m <= t/2 일 때).
(1.6) T >= 0, n <= 1 이면 R >= 1 이고 R^2 >= rho t_-^2 b/(14 log(b t_+^2)).
(1.7) T >= 0, n <= 1 이면 S = 1/n^2 <= 18 log(3R) + 35."""
from lib3 import *
mp.dps=40
def one(a,rho,b,eps):
    X=mix(a,rho,b);p=1-mpf(eps);D=CM.data(X,p);rho_=mpf(rho);eps=mpf(eps)
    t,m,be,E,T=D['t'],D['m'],D['be'],D['E'],D['T'];X1X=X(0,mpf(1))-X(0,p);ap=X(1,p);B=X(2,mpf(1));R=b*eps
    D1=X1X/eps-ap;D2=1-X1X/eps;d=(1-p**b)/(b*eps)-p**(b-1)
    lhs=be*(E-D['h']);rhs=(t-m)/eps*(t*D1+m*D2)
    n=m*sqrt(B);ub=log(t/m)/2-t*t*rho_*d/(4*eps)
    return dict(R=R,n=n,T=T,idres=abs(lhs-rhs)/(1+abs(lhs)),D1ok=D1>=rho_*d,D2ok=D2>=0,dok=d>=min(R,1/R)/7,dratio=d/min(R,1/R),ub=ub,t=t,m=m,S=1/n**2)
worst=0;bad=0;cnt=0;mind=9;maxgap=-9
for a,rho in((3,'.5'),(4,'.6'),(5,'.1'),(8,'.8'),(3,'.05'),(20,'.95')):
    tmin=min(one(a,rho,b,e)['t'] for b in(40,2560,655360) for e in('1e-6','1e-3','1e-2'))
    for b in(640,2560,40960,655360,10**7):
        for lR in range(-12,13):
            R=mpf(10)**(mpf(lR)/4);eps=R/b
            if eps>mpf('.02'):continue
            o=one(a,rho,b,eps);cnt+=1;worst=max(worst,o['idres']);mind=min(mind,o['dratio'])
            if not(o['D1ok'] and o['D2ok'] and o['dok']):bad+=1
            if o['n']<=1 and o['m']<=o['t']/2:
                maxgap=max(maxgap,o['T']-o['ub'])
                if o['T']>=0:
                    # (1.6), (1.7): 증명의 상수 그대로. t_-^2 = (e(1-rho)/(8a))^2/2, t_+^2 = 2^(a-3)/(1-rho) ((A.7))
                    r_=mpf(rho);tm2=(mp.e*(1-r_)/(8*a))**2/2;tp2=mpf(2)**(a-3)/(1-r_)
                    ok6=(o['R']>=1) and (o['R']**2>=r_*tm2*b/(14*log(b*tp2))) and (tm2<=o['t']**2<=tp2)
                    ok7=o['S']<=18*log(3*o['R'])+35
                    if not(ok6 and ok7):bad+=1;print('  (1.6)/(1.7) 위반?',a,rho,b,mp.nstr(R,4))
print('점',cnt,'| (1.2) 항등식 상대 잔차 최대',mp.nstr(worst,3),'| d/min(R,1/R) 최소',mp.nstr(mind,4),'(>= 1/7 = .1429)','| 부등식 위반',bad,'| max (T - 상계(1.4))',mp.nstr(maxgap,4),'(<= 0 이어야)')
# R <= 1 에서 T < 0, 그리고 T >= 0 인 점들의 R, S = 1/n^2, 16 log(3R)
print('R <= 1 에서 n <= 1 인 점의 max T:')
for a,rho in((3,'.5'),(5,'.1'),(20,'.95'),(3,'.05')):
    for b in(40,160,640,2560,40960):
        mx=-mpf(10)**9
        for lR in range(-40,1):
            R=mpf(10)**(mpf(lR)/8);eps=R/b;o=one(a,rho,b,eps)
            if o['n']<=1:mx=max(mx,o['T'])
        print('  a',a,'rho',rho,'b',b,'max T =',mp.nstr(mx,5))
print('T = 0 점 (가까운 가지): R, R/sqrt(b/log b), S = 1/n^2, 2 log R, 18 log(3R) + 35')
for a,rho in((3,'.5'),(5,'.1'),(8,'.8')):
    for b in(2560,40960,655360,10**7,10**9):
        e=eps_for(a,rho,b,0,'T');o=one(a,rho,b,e)
        print('  a',a,'rho',rho,'b',b,'R',mp.nstr(o['R'],5),'R/sqrt(b/log b)',mp.nstr(o['R']/sqrt(b/log(mpf(b))),4),'n',mp.nstr(o['n'],4),'S',mp.nstr(o['S'],4),'2logR',mp.nstr(2*log(o['R']),4),'18log3R+35',mp.nstr(18*log(3*o['R'])+35,4))
