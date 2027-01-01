"""보조정리 A 의 수치 대조 (AR.md 1절). 실행: python a1_lemA.py"""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'e1check')
from common import *
from identities import theta as Th
from mpmath import findroot,nstr,pi
def ua(a):
    a=mpf(a);F=lambda u:-log(u)-(1-u)-(1-u)**2/(a*u);lo,hi=mpf(10)**-30,1/(a-1)
    for _ in range(int(mp.prec)+40):
        c=(lo+hi)/2
        if F(c)<0:lo=c
        else:hi=c
    return lo
print('== (c) w = u_a (a-1) < 1.  phi(s) = log s - 2(s-1)/(s+1) = F(1/(a-1)), s = a-1')
mp.dps=30
for a in(3,4,5,8,20,100,1000,10**6):
    u=ua(a);s=mpf(a-1);phi=log(s)-2*(s-1)/(s+1);Fc=-log(1/s)-(1-1/s)-(1-1/s)**2/(a/s)
    lowb=(mp.e/(8*a))**2
    print(' a',a,'u_a',nstr(u,8),'w',nstr(u*(a-1),8),'F(1/(a-1))',nstr(Fc,8),'phi',nstr(phi,8),'w log a',nstr(u*(a-1)*log(a),5),'u_a > (e/(8a))^2:',bool(u>lowb))
print('== (a),(b) 극한과 O(eps) 오차. 열: b, 그리고 (양 - 극한)/eps')
for a,rho,x in((4,'.6','.45'),(3,'.3','.35'),(8,'.8','.4'),(3,'.05','.1')):
    print('# a',a,'rho',rho,'x',x)
    for b in(640,2560,10240,40960,655360,10485760):
        if (a%2==1 and b%2==1):continue
        D=setup(a,rho,x,b,extra=40);eps,p,X=D['eps'],D['p'],D['X'];rh=D['rho'];xx=D['x'];va=(1-rh)*(a-1)
        u0=ua(a);t0=sqrt(u0/(1-rh));w0=u0*(a-1);n0=xx/(t0*sqrt(rh));M0=1/(rh*t0);Y0=1/M0+rh*xx**2*M0
        th=X(0,p)/(p*X(1,p));u=D['u'];Fp=(1-u)/u**2*(th*(1+u)-u)
        M=D['m']/eps;Y=D['y']*eps;Eh=(D['E']-D['h'])/eps
        lims=dict(t=(D['t'],t0),M=(M,M0),Y=(Y,Y0),bet_eps=(D['be']*eps,t0),Eh=(Eh,Y0/xx**2+va*t0/2),n=(D['n'],n0),
                  b0=(D['b0'],(1-u0)/((1-rh)*t0)),lam=(D['la'],1/t0+va*t0),h=(D['h'],(1/t0+va*t0)/a),
                  Tshift=(D['T']-log(xx**2/eps)/2,-mpf(1)/2-1/(2*n0**2)-log(n0)-w0/4))
        # (b) 의 정확한 분해: (E-h)/eps = t (D1 - a')/eps + M (1 - D1), D1 = (xi(1)-xi(p))/eps
        D1=(X(0,mpf(1))-X(0,p))/eps;a1=X(1,p);chk=D['t']*(D1-a1)/eps+M*(1-D1)-Eh
        # Sigma(E,y) - log(1/eps)
        B=D['B'];E,y=D['E'],D['y'];x1=X(0,mpf(1));det=x1*(1+B)-1;Q=((1+B)*E*E-2*E*y+x1*y*y)/det
        Sig=mpf(1)/2+Th(B,y)-Q/2;h0=(1/t0+va*t0)/a;al=(1-rh)/a
        Siglim=mpf(1)/2+n0**2/2-log(M0)-(h0**2/al+Y0**2/(rh*xx**2))/2
        pb=p**b
        print(' b',b,'eps',nstr(eps,3),'F\'(u)',nstr(Fp,5),'u<th/(1-th)',bool(u<th/(1-th)),'(u-u_a)/p^b',nstr((u-u0)/pb,5),'(th-1/a)/p^b',nstr((th-mpf(1)/a)/pb,5),'분해 잔차',nstr(chk,2))
        print('   '+' '.join('%s %s'%(k,nstr((v[0]-v[1])/eps,5)) for k,v in lims.items()))
        print('   Sigma(E,y)-log(1/eps)',nstr(Sig-log(1/eps),8),'극한',nstr(Siglim,8),'(차)/eps',nstr((Sig-log(1/eps)-Siglim)/eps,4),'| Sigma(E,y)-T',nstr(Sig-D['T'],6),'T',nstr(D['T'],6),'n',nstr(D['n'],5),flush=True)
