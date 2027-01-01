"""s1: [틈 K2]. 표 1 (P_a), 표 2 (Del = P_ex - P_red, eps_v) 의 닫힌 식과 한계, kappa 미분 1, 2계, det P_red, ||P_red^-1||."""
from klib import *
import time
nm=lambda M:max(abs(M[i,j]) for i in range(M.rows) for j in range(M.cols))
for a,rho in CASES:
    for b,tg,wh in PTS:
        D=setup(a,rho,b,tg,wh,extra=50);eps,R,p,rh,al=D['eps'],D['R'],D['p'],D['rho'],D['al'];th=exp(-mpf('.444')*R);e72=exp(-mpf('.72')*R);se=sqrt(eps)
        # 표 2 의 한계 (성분 (i,j), 0 부터)
        bd={(0,0):rh/b*th,(0,1):rh*th,(1,1):rh*b*th,(0,2):1.3*rh*se*th,(1,2):1.3*rh*b*se*th,(2,2):1.7*rh*R*th,
            (0,4):1.3*rh*se*e72,(1,4):1.3*rh*b*se*e72,(2,4):rh*(1.1+1.7*R)*e72,(4,4):1.02*rh*exp(-R)}
        r1=r2=r3=r4=0;rb=0;rpa=0;rinv=0;rdet=0;rev=0;rDM=10
        for kap in omega_pts(6):
            C=closed(D,kap);M=pair_mats(D,C['k'])
            r1=max(r1,nm(C['Pred']-M['Pred'])/nm(M['Pred']));dd=M['Pex']-M['Pred'];r2=max(r2,nm(C['Del']-dd)/nm(dd));r3=max(r3,nm(C['ev']-M['ev'])/nm(M['ev']))
            for ij,v in bd.items():rb=max(rb,abs(C['Del'][ij])/v)
            rpa=max(rpa,nm(C['Pa'])/(2*al*a*a))
            for i in range(5):
                for j in range(5):
                    if (min(i,j),max(i,j)) not in bd and abs(C['Del'][i,j])!=0:r4=1
            s=C['s'];s11,s12,s22=sig3(D,s);DM=s11*(rh+s*s22)-s*s12**2;rDM=min(rDM,abs(DM)/(rh*D['va']/2))
            dt=(b-a)**2*rh/b*al*p**a*al*a*p**(a-1)*s*s*DM;from mpmath import det
            rdet=max(rdet,abs(det(M['Pred'])/dt-1))
            Pi_=inverse(M['Pred']);rinv=max(rinv,nm(Pi_)*eps**2)
            evb=sqrt(rh/b*th);rev=max(rev,abs(C['ev'][0])/evb,abs(C['ev'][1])/(b*evb),abs(C['ev'][2])/(1.3*b*se*evb))
        # 실수 kappa 에서의 1, 2계 미분 (중심 차분) 대 코시 한계 j! 40^j x (표의 한계), 그리고 참 크기 (2.1R+5)^j x |성분| 의 한계
        h=mpf(10)**-12;rc1=rc2=0;rt1=rt2=0;rp1=rp2=0
        for kap in [mpf(x)/100 for x in (-25,-12,0,10,20,25)]:
            C0,Cp,Cm=closed(D,kap),closed(D,kap+h),closed(D,kap-h)
            for ij,v in bd.items():
                d1=abs(Cp['Del'][ij]-Cm['Del'][ij])/(2*h);d2=abs(Cp['Del'][ij]+Cm['Del'][ij]-2*C0['Del'][ij])/h**2
                rc1=max(rc1,d1/(40*v));rc2=max(rc2,d2/(3200*v))
                # 실수점에서의 표 한계 (theta 대신 chi^2 + p^b 의 실수값)
                vr=v/th*(abs(C0['chi2'])+p**b) if ij in ((0,0),(0,1),(1,1),(0,2),(1,2),(2,2)) else v/(e72 if ij!=(4,4) else exp(-R))*(abs(C0['k'])**b if ij!=(4,4) else p**b)
                rt1=max(rt1,d1/((2.1*R+5)*vr));rt2=max(rt2,d2/((2.1*R+5)**2*vr))
            rp1=max(rp1,nm(Cp['Pa']-Cm['Pa'])/(2*h)/se);rp2=max(rp2,nm(Cp['Pa']+Cm['Pa']-2*C0['Pa'])/h**2/se)
        print(a,rho,b,'n',mp.nstr(D['n'],3),'R',mp.nstr(R,4),'| 닫힌식 잔차 P_red',mp.nstr(r1,2),'Del',mp.nstr(r2,2),'eps_v',mp.nstr(r3,2),'표 밖 0 아닌 성분',r4,
              '| Omega: max |Del_ij|/한계',mp.nstr(rb,3),'|eps_v|/한계',mp.nstr(rev,3),'|P_a|/(2 al a^2)',mp.nstr(rpa,3),'| det 식 잔차',mp.nstr(rdet,2),'min|D_M|/(rho v_a/2)',mp.nstr(rDM,4),'max|P_red^-1| eps^2',mp.nstr(rinv,4),
              '| 미분/코시한계 j=1,2:',mp.nstr(rc1,3),mp.nstr(rc2,3),'| 미분/((2.1R+5)^j x 실수 한계):',mp.nstr(rt1,3),mp.nstr(rt2,3),'| P_a 미분/sqrt(eps):',mp.nstr(rp1,3),mp.nstr(rp2,3),flush=True)
