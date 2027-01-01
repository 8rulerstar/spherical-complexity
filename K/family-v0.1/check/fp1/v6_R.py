"""5절 (보조정리 R 을 새 범위에서). 점: T = 0 (n = n*(b)) 과 n = .9, b = 2560 ~ 655360. lemAR/rlib.py 의 축소 모형을 쓴다.
(5.1) |T_ex - T_red| / (b (p^b + chi^2)) (오일러 자료, kappa = -.2, 0, .2),  (5.2) ||P_ex - P_red|| / (b^3 (p^b + chi^2)),  (5.3) lam_min(P_red)/min(1/b, s^2),
(5.5) (ii) 의 뢰브너 부등식: (1+th0) S_g^{tau tau} (+) (1 + 1/th0) S_g^{zz} - S_g 의 최소 고윳값 (>= 0), ||S_g^{zz}|| / (b p^(b-2))."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'lemAR')
from lib import *
import rlib
from rlib import Tex,Tred,Pred,Pex,pairdata,lmin,opnorm,mono
from mpmath import eigsy
print('열: a rho b 점 n R p^b | kappa: (T_ex-T_red)/(b(p^b+chi2)), |P_ex-P_red|/(b^3(p^b+chi2)), lam_min/min(1/b,s^2) ... | (ii): 최소 고윳값/|S_g|, |S_g^zz|/(b p^(b-2)), del_2 = (1+1/th0)|S_g^zz|')
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2')):
    for b in (2560,40960,655360):
        mp.dps=40
        for name,eps in (('T0',eps_at(a,rho,b,'T',0)),('n.9',eps_at(a,rho,b,'n','.9'))):
            mp.dps=40;R=float(b*eps);mp.dps=int(R/2.3)*2+90
            q=Q(a,rho,b,eps);p=q.p;pb=p**b;X=q.X;out=[]
            for kap in ('-.2','0','.2'):
                k=p+mpf(kap)*eps;hp=q.h;lp=a*hp/sqrt(p);chi2=(k*k/p)**b;s=1-k*k/p
                te=Tex(X,p,q.E,q.y,k,hp,lp,mpf(0));tr=Tred(a,rho,b,p,q.E,q.y,k,hp,mpf(0))
                pts,gz,mu=pairdata(p,k,hp,lp,mpf(0));Pr,F,own=Pred(a,rho,b,pts,[True,False]);Pe,_,_=Pex(a,rho,b,pts,[True,False])
                out+=[kap+':',N((te-tr)/(b*(pb+chi2)),3),N(opnorm(Pe-Pr)/(mpf(b)**3*(pb+chi2)),2),N(lmin(Pr)/min(mpf(1)/b,s*s),3)]
            # (ii): 쌍 (tau, z), k = p. 자료 6개: tau (값, 좌표 미분 2), z (값, 좌표 미분 2)
            xg=mono(q.rho/b,b);tau=[mpf(1),mpf(0)];z=[p,sqrt(p-p*p)];o=mpf(1);O=mpf(0)
            F=[(tau,o,[O,O]),(tau,O,[o,O]),(tau,O,[O,o]),(z,o,[O,O]),(z,O,[o,O]),(z,O,[O,o])]
            Sg=matrix(6)
            for i in range(6):
                for j in range(6):Sg[i,j]=cov(xg,F[i],F[j])
            th0=sqrt(pb);Up=matrix(6)
            for i in range(6):
                for j in range(6):
                    if i<3 and j<3:Up[i,j]=(1+th0)*Sg[i,j]
                    elif i>=3 and j>=3:Up[i,j]=(1+1/th0)*Sg[i,j]
            zz=matrix(3)
            for i in range(3):
                for j in range(3):zz[i,j]=Sg[3+i,3+j]
            print(a,rho,b,name,N(q.n,3),N(R,4),N(pb,2),'|',*out,'| (ii):',N(lmin(Up-Sg)/opnorm(Sg),2),N(opnorm(zz)/(b*p**(b-2)),4),N((1+1/th0)*opnorm(zz),2),flush=True)
