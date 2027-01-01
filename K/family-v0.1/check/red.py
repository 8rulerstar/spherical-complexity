"""축소 모형의 쌍 지수 T_red (b 차 항은 tau 자신에서만) 과 정확한 지수의 대조.
T_red = 1 + Th_B(y') + Th_V(mu) + (1/2) log[(p-k^2)/(xi_a'(p) - xi_a'(k)^2)] - Q_red/2,
Q_red = g^2 b/rho + h'^2/(al p^a) + rho'^2/(al a p^(a-1)) + (F-m1, -m2)(Sig + diag(0,rho))^{-1}(F-m1, -m2)',
g = (y'-aE)/(b-a), F = (bE-y')/(b-a), al = (1-rho)/a, cos th = k/sqrt p,
(m1, m2), Sig: phi(th), phi'(th) 의 조건부 평균과 공분산 (phi(0) = h' p^{-a/2}, phi'(0) = rho' p^{-(a-1)/2} 가 주어짐), Cov phi = al cos^a."""
import sys
from fam import *
from mpmath import matrix,inverse,log,cos,sin,acos,diff
def Th(V,x):
    t=2/(x+sqrt(x*x-4*V));return V*t*t/2-log(t)
def cov(xi,x,i,y,j):
    q=x[0]*y[0]+x[1]*y[1]
    if i<0 and j<0:return xi(0,q)
    if i<0:return xi(1,q)*x[j]
    if j<0:return xi(1,q)*y[i]
    return xi(1,q)*(1 if i==j else 0)+xi(2,q)*y[i]*x[j]
def Texact(X,p,E,yp,k,hp,lp,rp):
    r=sqrt(p-k*k);z=(k,r);pts=[(mpf(1),mpf(0)),z];L=[(q,i) for q in pts for i in(-1,0,1)]
    S=matrix([[cov(X,q,i,w,j) for w,j in L] for q,i in L]);zh=(k/sqrt(p),r/sqrt(p));xh=(r/sqrt(p),-k/sqrt(p))
    d=matrix([E,yp,0,hp,lp*zh[0]+rp*xh[0],lp*zh[1]+rp*xh[1]]);Q=(d.T*inverse(S)*d)[0];mu=lp/sqrt(p)-k*rp/(sqrt(p)*r)
    return 1+Th(X(2,mpf(1)),yp)+Th(X(2,p),mu)+log((p-k*k)/(X(1,mpf(1))*X(1,p)-X(1,k)**2))/2-Q/2
def Tred(a,rho,b,p,E,yp,k,hp,rp):
    rho=mpf(rho);al=(1-rho)/a;B=(1-rho)*(a-1)+rho*(b-1);V=(1-rho)*(a-1)*p**(a-2);xa=lambda q:(1-rho)*q**(a-1)
    th=acos(k/sqrt(p));C=lambda s:al*cos(s)**a;C1=lambda s:diff(C,s);C2=lambda s:diff(C,s,2)
    A0=hp*p**(-mpf(a)/2);A1=rp*p**(-mpf(a-1)/2)
    # (phi(0), phi'(0)) 와 (phi(th), phi'(th)) 의 공분산: Cov(phi(s),phi(s'))=C(s-s'), Cov(phi'(s),phi(s'))=C'(s-s'), Cov(phi'(s),phi'(s'))=-C''(s-s')
    S00=matrix([[C(0),0],[0,-C2(0)]]);S10=matrix([[C(th),-C1(th)],[C1(th),-C2(th)]]);S11=S00
    m=S10*inverse(S00)*matrix([A0,A1]);Sig=S11-S10*inverse(S00)*S10.T
    g=(yp-a*E)/(b-a);F=(b*E-yp)/(b-a);vv=matrix([F-m[0],-m[1]]);M=Sig+matrix([[0,0],[0,rho]])
    Q=g*g*b/rho+hp**2/(al*p**a)+rp**2/(al*a*p**(a-1))+(vv.T*inverse(M)*vv)[0];lam=a*hp/p;mu=lam-k*rp/(sqrt(p)*sqrt(p-k*k))
    return 1+Th(B,yp)+Th(V,mu)+log((p-k*k)/(xa(p)-xa(k)**2))/2-Q/2
if __name__=='__main__':
    a=4;rho='.6';x=mpf('.45')
    for b in(640,2560):
        mp.dps=int(float(x)*b**.5/2.3)*2+60;X=mix(a,rho,b);eps=x/sqrt(mpf(b));p=1-eps;D=data(X,p);E,y,h,la,T=D['E'],D['y'],D['h'],D['la'],D['T']
        print('b',b,'p^b',mp.nstr(p**b,3),'오일러 어긋남 la p - a h',mp.nstr(la*p-a*h,3))
        for kap,dy,dh,rp in((0,0,0,0),('-.2',0,0,0),('.1','.01',0,0),('-.2','-.02','-.5','-.02'),('.15','.03','-1','.03')):
            k=p+mpf(kap)*eps;yp=y*(1+mpf(dy));hp=h+mpf(dh)*eps;lp=sqrt(p)*a*hp/p   # 오일러 관계를 만족하는 l'
            te=Texact(X,p,E,yp,k,hp,lp,mpf(rp));tr=Tred(a,rho,b,p,E,yp,k,hp,mpf(rp))
            print('  kap',kap,'dy',dy,'dh',dh,'rho\'',rp,'정확',mp.nstr(te-T,10),'축소',mp.nstr(tr-T,10),'차',mp.nstr(te-tr,3),flush=True)
