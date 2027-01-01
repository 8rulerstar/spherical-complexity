"""s2: 보조정리 D1. Phi_eps = T_red - T 와 극한 Phi_0 (극한 상수 w, n 은 eps = 0 의 값) 의 차를 eps 로 나눈 것이
b 가 커져도 유계인지, 그리고 1계, 2계 미분 (중심 차분, 폭 d) 의 차도 그런지 본다."""
from dc_lib import *
import itertools
PTS=[(0,0,0,0),('-.2',0,0,0),('-.2','.05','-.1','-.1'),('.1','-.05','-.2','.05'),('.2','.1',0,'.1'),('-.3','-.1','-.3','-.3'),('.3','1.5','-2','.2'),('-.4','-.6','-5','-1.5')]
d=mpf('1e-3');NM=('kap','Y','eta','r')
def hess(f,z):
    n=len(z);g=[0]*n;H=[[0]*n for _ in range(n)];f0=f(z)
    def sh(i,s,j=None,t=0):
        w=list(z);w[i]+=s*d
        if j is not None:w[j]+=t*d
        return f(w)
    for i in range(n):
        fp,fm=sh(i,1),sh(i,-1);g[i]=(fp-fm)/(2*d);H[i][i]=(fp-2*f0+fm)/d**2
        for j in range(i):
            H[i][j]=H[j][i]=(sh(i,1,j,1)-sh(i,1,j,-1)-sh(i,-1,j,1)+sh(i,-1,j,-1))/(4*d*d)
    return f0,g,H
for a,rho,x in((4,'.6','.45'),(3,'.3','.35')):
    L=lim(a,rho,x);Y0=L['n']+1/L['n'];print('a',a,'rho',rho,'x',x,'w',mp.nstr(L['w'],6),'n0',mp.nstr(L['n'],6))
    ref={}
    for P in PTS:
        z=[mpf(P[0]),Y0+mpf(P[1]),mpf(P[2]),mpf(P[3])];ref[P]=hess(lambda w:Phi0(L,*w),z)
    for b in(10240,163840,2621440):
        D=setup(a,rho,x,b,extra=40);eps=D['eps'];print(' b',b,'eps',mp.nstr(eps,4),'(n-n0)/eps',mp.nstr((D['n']-L['n'])/eps,4))
        for P in PTS:
            z=[mpf(P[0]),Y0+mpf(P[1]),mpf(P[2]),mpf(P[3])];f0,g,H=hess(lambda w:Phi(D,*w),z);r0,rg,rH=ref[P]
            dg=max(abs(g[i]-rg[i]) for i in range(4));dH=max(abs(H[i][j]-rH[i][j]) for i in range(4) for j in range(4))
            print('   (kap,dY,eta,r)=%-22s Phi_0 %-12s (Phi_eps-Phi_0)/eps %-9s max|d grad|/eps %-9s max|d Hess|/eps %s'%(','.join(map(str,P)),mp.nstr(r0,8),mp.nstr((f0-r0)/eps,4),mp.nstr(dg/eps,4),mp.nstr(dH/eps,4)),flush=True)
