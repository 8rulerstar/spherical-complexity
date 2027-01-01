"""s1: 닫힌 꼴 (1.1)-(1.3) 의 대조. (i) 33-family/red.py 의 Tred (수치 미분으로 만든 Sig) 와 dc_lib.Tred,
(ii) 정확한 쌍 지수 Texact (오일러 자료) 와의 차 (보조정리 R (i) 의 크기), (iii) 항등식 1+w-(1+w)^2/(a u) = log u."""
from dc_lib import *
import red
a=4;rho='.6';x='.45'
for b in(640,2560):
    D=setup(a,rho,x,b);p,E,y,h,eps,X=D['p'],D['E'],D['y'],D['h'],D['eps'],D['X']
    print('b',b,'p^b',mp.nstr(p**b,3))
    for kap,dy,dh,rp in((0,0,0,0),('-.2',0,0,0),('.1','.01',0,0),('-.2','-.02','-.5','-.02'),('.15','.03','-1','.03'),('-.3','.2','-3','-.3')):
        k=p+mpf(kap)*eps;yp=y*(1+mpf(dy));hp=h+mpf(dh)*eps;rp=mpf(rp);lp=sqrt(p)*a*hp/p
        t1=Tred(D,k,yp,hp,rp);t2=red.Tred(a,rho,b,p,E,yp,k,hp,rp);t3=red.Texact(X,p,E,yp,k,hp,lp,rp)
        print('  kap %s dy %s dh %s rho\' %s | 닫힌 꼴 - red.py %s | 정확 - 닫힌 꼴 %s'%(kap,dy,dh,rp,mp.nstr(t1-t2,3),mp.nstr(t3-t1,3)),flush=True)
for a in(3,4,5,8,20):
    L=lim(a,'.5','.4');u,w=L['u'],L['w'];print('a',a,'u_a',mp.nstr(u,8),'w',mp.nstr(w,8),'항등식 잔차',mp.nstr(1+w-(1+w)**2/(a*u)-log(u),3))
