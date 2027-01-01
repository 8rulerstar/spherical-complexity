"""s5: (C1). (i) 순수 a-스핀 (공분산 al (x.y)^a) 의 반지름 sqrt p 구 위 쌍 지수 (4x4: 값과 평면 안 접선 미분) - 2 c_a(h)
 = Subag 의 Q_a^u(r) (AOP3.tex 식 (64)), r = q/p, u = h/sqrt(al p^a).  원천 계수 alpha = u D1/D2, gamma s = -u r^{a-1}(1-r^2)/D2.
(ii) 정확한 혼합 모형의 L1(q) (identities.K) 와 Q_a^u(q/p) 의 차.
(iii) 르장드르 상계의 오차 l4' S_g4 l4 (b 차 부분에 순수 원천을 적용한 분산) 의 크기.
(iv) Q^u = Q^{u_th} - (u_th^2 - u^2) g0, sup Q/r^2."""
from dc_lib import *
from identities import K
def Qs(a,r,u):
    D2=1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r);return log((1-r*r)/(1-r**(2*a-2)))/2+u*u*(r**a-r**(2*a-2))/D2
def g0(a,r):return (r**a-r**(2*a-2))/(1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r))
def S4(xi,p,q):
    """(f(z), d_e f(z), f(z'), d_e' f(z')) 의 공분산 (N 배). e, e' 는 평면 안 단위 접선, 서로를 향한다."""
    r=q/p;s=sqrt(1-r*r);z=(sqrt(p),mpf(0));zp=(sqrt(p)*r,sqrt(p)*s);e=(mpf(0),mpf(1));ep=(s,-r)
    F=[(z,1,(0,0)),(z,0,e),(zp,1,(0,0)),(zp,0,ep)]
    def cv(A,Bx):
        (x,c,w),(y,d,zz)=A,Bx;qq=x[0]*y[0]+x[1]*y[1];wy=w[0]*y[0]+w[1]*y[1];zx=zz[0]*x[0]+zz[1]*x[1];wz=w[0]*zz[0]+w[1]*zz[1]
        return c*d*xi(0,qq)+c*xi(1,qq)*zx+d*xi(1,qq)*wy+xi(1,qq)*wz+xi(2,qq)*wy*zx
    return matrix([[cv(A,Bx) for Bx in F] for A in F])
def mono(c,k):
    def f(j,q):
        w=c
        for i in range(j):w=w*(k-i)
        return w*q**(k-j)
    return f
for a,rho,x,b in((4,'.6','.45',2560),(3,'.3','.35',2560),(3,'.3','.35',640),(5,'.5','.4',2560)):
    D=setup(a,rho,x,b);p,h,la,al,V,X,rh=D['p'],D['h'],D['la'],D['al'],D['V'],D['X'],D['rho'];u=h/sqrt(al*p**a)
    uth=sqrt(2*mpf(a-1)/(a-2)*log(a-1));xa=mono(al,a);xg=mono(rh/b,b)
    ca=mpf(1)/2+Th(V,a*h/p)+log(p/((1-rh)*p**(a-1)))/2-h*h/(2*al*p**a)
    print('a',a,'rho',rho,'b',b,'p^b',mp.nstr(p**b,3),'u',mp.nstr(u,10),'u_th',mp.nstr(uth,8),'c_a(h) (순수 한 점 지수)',mp.nstr(ca,3),'라그랑주 어긋남 la - a h/p',mp.nstr(la-a*h/p,3))
    for rr in('.3','-.3','.6','-.6','.9','-.9','.99','-.99','.9999','-.9999','.999999'):
        r=mpf(rr);q=r*p;Sa=S4(xa,p,q);Sg=S4(xg,p,q);d=matrix([h,0,h,0]);l4=inverse(Sa)*d;Qa=(d.T*l4)[0]
        Kp=1+2*Th(V,a*h/p)+log((p*p-q*q)/(((1-rh)*p**(a-1))**2-((1-rh)*q**(a-1))**2))/2-Qa/2
        D1=1-r**a+(a-1)*r**(a-2)*(1-r*r);D2=1-r**(2*a-2)+(a-1)*r**(a-2)*(1-r*r);s=sqrt(1-r*r)
        al_=l4[0]*sqrt(al*p**a);ga_=l4[1]*sqrt(al*p**a)/sqrt(p)   # 단위 구 눈금의 alpha, gamma
        ex=K(X,[[sqrt(p),mpf(0)],[q/sqrt(p),sqrt(p-q*q/p)]],[h,h],[la,la])
        print('  r %9s Q %-13s (i) 순수-2c_a-Q %-9s alpha-uD1/D2 %-9s gamma s+u r^(a-1)(1-r^2)/D2 %-9s | (ii) L1정확-Q %-10s | (iii) l\'S_g l %-9s alpha %-8s gamma*s %s'%(rr,mp.nstr(Qs(a,r,u),8),mp.nstr(Kp-2*ca-Qs(a,r,u),2),mp.nstr(al_-u*D1/D2,2),mp.nstr(ga_*s+u*r**(a-1)*(1-r*r)/D2,2),mp.nstr(ex-Qs(a,r,u),3),mp.nstr((l4.T*Sg*l4)[0],3),mp.nstr(al_,4),mp.nstr(ga_*s,4)),flush=True)
    best=max((Qs(a,mpf(j)/2000,u)/(mpf(j)/2000)**2,mpf(j)/2000) for j in range(-1999,2000) if j)
    r0=min(mpf(1)/2,9/(64*uth**2));print('  (iv) 격자 sup Q/r^2 =',mp.nstr(best[0],6),'(r =',mp.nstr(best[1],5),'), Q(1) =',mp.nstr(-log(a-1)/2+u*u*mpf(a-2)/(4*(a-1)),6),', r0 =',mp.nstr(r0,4),', (u_th^2-u^2) g0(r0) =',mp.nstr((uth**2-u*u)*g0(a,r0),4),
        ', max_{0<r<=r0} (Q + r^2/4) =',mp.nstr(max(Qs(a,r0*j/200,u)+(r0*j/200)**2/4 for j in range(1,201)),3),', max_r Q^{u_th} =',mp.nstr(max(Qs(a,mpf(j)/2000,uth) for j in range(1,2000)),3))
