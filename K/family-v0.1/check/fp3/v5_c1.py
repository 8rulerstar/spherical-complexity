"""v5: (C1). 식 (8.1)-(8.9).
(i)   u' = H_a/sqrt(al p^a) 와 E_0(a) (Subag (eq:54) 의 Theta_a 의 영점), u_th(a) = sqrt(2 (a-1) log(a-1)/(a-2)).
(ii)  정확한 L1(q) 와 Q_a^{u'}(q/p) 의 차 de, 그 1, 2계 차분 (|q| <= p/2), L1(0), L1'(0).
(iii) (8.5): L1 <= Q_a^{u'}(r) + err (r > 0, 끝 r -> 1 까지), a 홀수 r < 0: L1 <= -(1/2) log(1+r^2+...) + err.
(iv)  sup Q/r^2 (격자) 와 보조정리 C1 의 상수."""
from lib3 import *
from identities import K
def Q(a,u,r):
    D2=1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r);return log((1-r*r)/(1-r**(2*a-2)))/2+u*u*(r**a-r**(2*a-2))/D2
def E0(a):
    f=lambda u:mpf(1)/2+log(mpf(a-1))/2-u*u/2+Th1(sqrt(mpf(a)/(a-1))*u)
    lo=2*sqrt(mpf(a-1)/a);hi=lo+3
    for _ in range(200):
        c=(lo+hi)/2
        if f(c)>0:lo=c
        else:hi=c
    return lo
for a,rho,b,n in((3,'.5',2560,.8),(4,'.6',2560,.61),(5,'.1',40960,.85),(8,'.8',2560,.7),(3,'.5',40960,.6)):
    D=setup(a,rho,b,n,'n',extra=60);p,h,la,X=D['p'],D['h'],D['la'],D['X'];Ha0,Hg0,hg0,sd=ref_euler(D);up=Ha0/sqrt(D['al']*p**a)
    uth=sqrt(2*mpf(a-1)/(a-2)*log(mpf(a-1)));e0=E0(a);one=K(X,[[sqrt(p)]],[h],[la])
    L1=lambda q:K(X,[[sqrt(p),mpf(0)],[q/sqrt(p),sqrt(p-q*q/p)]],[h,h],[la,la])-2*one
    print('a',a,'rho',rho,'b',b,'R',mp.nstr(D['R'],4),"| u' =",mp.nstr(up,9),'E_0(a) =',mp.nstr(e0,9),'u_th =',mp.nstr(uth,9),"(u'-E_0)/p^(b-a) =",mp.nstr((up-e0)/p**(b-a),3),'| c(h,la) =',mp.nstr(one,2),'hg^2 =',mp.nstr(hg0**2,3),'b p^(b-a) =',mp.nstr(b*p**(b-a),3))
    dd=mpf(10)**-12;print('   L1(0) =',mp.nstr(L1(mpf(0)),2),"L1'(0) =",mp.nstr((L1(dd)-L1(-dd))/(2*dd),2))
    mx0=mx1=mx2=0;hh=mpf(10)**-10
    for r in('-.5','-.3','-.1','-.01','.01','.1','.3','.5'):
        q=mpf(r)*p;de=lambda q:L1(q)-Q(a,up,q/p);v=de(q);mx0=max(mx0,abs(v));mx1=max(mx1,abs((de(q+hh)-de(q-hh))/(2*hh)));mx2=max(mx2,abs((de(q+hh)-2*v+de(q-hh))/hh**2))
    print('   |q| <= p/2: max|de| =',mp.nstr(mx0,2),"max|de'| =",mp.nstr(mx1,2),"max|de''| =",mp.nstr(mx2,2))
    out=[]
    for r in('.7','.9','.99','.9999','.999999'):
        q=mpf(r)*p;out.append('%s: %s'%(r,mp.nstr(L1(q)-Q(a,up,q/p),3)))
    print('   r > 1/2: L1 - Q =',', '.join(out))
    out=[]
    for r in('-.7','-.9','-.99','-.9999'):
        q=mpf(r)*p;rr=mpf(r)
        if a%2==1:out.append('%s: L1 %s <= %s'%(r,mp.nstr(L1(q),5),mp.nstr(-log(sum(rr**(2*j) for j in range(a-1)))/2,5)))
        else:out.append('%s: L1(q)-L1(-q) %s'%(r,mp.nstr(L1(q)-L1(-q),2)))
    print('   r < 0:',', '.join(out),flush=True)
print('(iv) sup_{0<r<=1} Q^u(r)/r^2 (u = E_0(a), 격자 2000), Q(1), 그리고 보조정리 C1 의 상수 c = min(1/4, (u_th^2-u^2) g_0(r_0))')
mp.dps=30
for a in(3,4,5,8,10,11,20,50):
    u=E0(a);uth=sqrt(2*mpf(a-1)/(a-2)*log(mpf(a-1)));g0=lambda r:(r**a-r**(2*a-2))/(1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r))
    sup=max(Q(a,u,mpf(i)/2000)/(mpf(i)/2000)**2 for i in range(1,2000));Q1=log(1/mpf(a-1))/2+u*u*mpf(a-2)/(4*(a-1));r0=min(mpf(1)/2,9/(64*uth**2))
    supth=max(Q(a,uth,mpf(i)/2000) for i in range(1,2000))
    print('  a',a,'E_0',mp.nstr(u,8),'u_th',mp.nstr(uth,8),'sup Q/r^2 (격자)',mp.nstr(max(sup,Q1),5),'Q(1)',mp.nstr(Q1,5),'r_0',mp.nstr(r0,4),'c',mp.nstr(min(mpf(1)/4,(uth**2-u**2)*g0(r0)),3),'| max_{격자} Q^{u_th} =',mp.nstr(supth,3),'(Subag 3부: <= 0)')
