"""v2: 보조정리 B (기준 자료의 전개, 오차 O(1/R)). 식 (2.1)-(2.9).
각 줄: 오차에 R 을 곱한 값 (유계여야 한다) 과 eps 로 나눈 값. n 은 T = 0 점부터 .95 까지, b 는 2560 ~ 1e9.
정밀도 40 자리로 충분하다 (지수적으로 작은 양과의 상쇄가 없다)."""
from lib3 import *
def row(a,rho,b,tgt,what):
    L=lim0(a,rho);e=eps_for(a,rho,b,tgt,what);D=setup_eps(a,rho,b,e,setdps=False)
    w,t0,va,h0=L['w'],L['t0'],L['va'],L['h0'];eps,p,R,n,t,m,E,h,y,B,T=D['eps'],D['p'],D['R'],D['n'],D['t'],D['m'],D['E'],D['h'],D['y'],D['B'],D['T'];rho_=D['rho'];al=D['al']
    S=1/n**2;Yn=n+1/n;X=D['X']
    Dd=(1-X(1,p))/rho_;epsB=(va-rho_)/(rho_*b)
    o={}
    o['n2 (2.1)']=(n**2-D['x']**2*(1+epsB)/(rho_*Dd**2*t**2),None)             # 정확한 항등식
    o['T (2.2)']=(T-(log(R)/2-log(n)-S/2-mpf(1)/2-w/4),1)
    e1=(E-h)/eps;o['e1 (2.3)']=(e1-((S+1)/t0+va*t0/2),1)
    o['beta eps (2.4)']=(D['be']*eps-t0,1);o['theta eps (2.4)']=((D['be']-D['b0'])/D['b0']*eps-t0/((1-L['u'])/((1-rho_)*t0)),1)
    g0=(y-a*E)/(b-a);G0=g0/eps;csig=n*sqrt(B)/(eps*(b-a));gB=b*B/(rho_*(b-a)**2);nepsE=n*a*E/sqrt(B)
    o['c_sigma (2.5)']=(csig-1/t0,1);o['gamma_B-1 (2.5)']=(gB-1,1);o['n eps_E (2.5)']=(nepsE,1)
    o['Delta0 (2.6)']=(e1-G0-va*t0/2,1)
    gam=g0*b/rho_-(b-a)*m;o['eps gamma (2.7)']=(gam*eps-t0,1)
    for kap in(mpf('-.25'),mpf('.2')):
        k=p+kap*eps;nu=1-2*kap;A=mpf(1)/2-(1+w)*kap/w
        v10=E-g0-(k/p)**a*h;o['v10/eps (2.8) kap=%s'%mp.nstr(kap,3)]=(v10/eps-va*t0*A,1)
        xa=lambda q:(1-rho_)*q**(a-1);mus=a*h/p
        P5=1+Th(B,y)+Th(D['V'],mus)+log((p-k*k)/(xa(p)-xa(k)**2))/2-(g0*g0*b/rho_+h*h/(al*p**a))/2
        o['Psi5-T (2.9) kap=%s'%mp.nstr(kap,3)]=(P5-T-log(nu)/2-w/4,1)
        Pd,Ch,Cr=dual(D,k);o['Psi_eps-psi kap=%s'%mp.nstr(kap,3)]=(Pd-psi(w,kap),1)
        o['eps C_h - t0 kap=%s'%mp.nstr(kap,3)]=(Ch*eps-t0,1);o['sqrt(eps) C_r + 2 kap t0/sqrt(nu) kap=%s'%mp.nstr(kap,3)]=(Cr*sqrt(eps)+2*kap*t0/sqrt(nu),1)
    return D,o
mp.dps=40
for a,rho in((3,'.5'),(5,'.1'),(8,'.8')):
    print('a',a,'rho',rho);tab={}
    cols=[]
    for b in(2560,655360,10**9):
        for tgt,what in((0,'T'),(.6,'n'),(.95,'n')):
            D,o=row(a,rho,b,tgt,what)
            if D['T']<-1e-9:continue
            cols.append('b=%.0e n=%s R=%s'%(b,mp.nstr(D['n'],3),mp.nstr(D['R'],4)))
            for key,(val,kind) in o.items():
                tab.setdefault(key,[]).append(mp.nstr(val,2) if kind is None else '%s|%s'%(mp.nstr(val*D['R'],3),mp.nstr(val/D['eps'],3)))
    print('  열:',' ; '.join(cols));print('  값: 오차 x R | 오차 / eps  ((2.1) 은 잔차 자체)')
    for key,v in tab.items():print('  %-42s'%key,'  '.join(v))
