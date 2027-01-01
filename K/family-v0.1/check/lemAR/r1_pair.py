"""R(i) 쌍: (1) Tred (rlib) = proof.md 2절의 닫힌 식 (33-family/red.py 의 Tred), (2) P_ex - P_red = J Del_g J' 의 닫힌 꼴 (AR.md (R.5)),
(3) lam_min(P_red) 의 하한 (R.10'), (4) 차이의 크기: (T_ex - T_red)/(p^b + chi^2), chi^2 = (k^2/p)^b."""
import sys
from rlib import *
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT);sys.path.insert(0,_ROOT+'E')
import importlib.util
spec=importlib.util.spec_from_file_location('redold',_ROOT+'red.py')
import os;os.chdir(_ROOT);redold=importlib.util.module_from_spec(spec);spec.loader.exec_module(redold)
def Delg(rho,b,p,k):
    r=sqrt(p-k*k);chi2=(k*k/p)**b;sp=sqrt(p);D=matrix(3)
    D[0,0]=-rho/b*chi2;D[0,1]=D[1,0]=-rho*chi2*r/k;D[1,1]=-rho*b*chi2*r*r/(k*k);D[2,2]=rho*p**(b-1)
    D[0,2]=D[2,0]=rho*k**(b-1)*r/sp;D[1,2]=D[2,1]=rho*k**(b-2)*(-k*k+(b-1)*r*r)/sp
    return D
CASES=[(4,'.6','.45'),(3,'.3','.35')]
pts5=[('0','0','0','0'),('-.2','0','0','0'),('-.2','-.02','-.5','-.02'),('.1','.01','0','0'),('.15','.03','-1','.03'),('.2','.03','-1','.03'),('.3','0','0','.02'),('.4','0','-.3','.02'),('-.4','.02','-.3','-.02')]
for a,rho,x in CASES:
    for b in(640,2560,10240,40960):
        D=setup(a,rho,x,b,extra=60);p,eps,E,y,h,la,T,X=D['p'],D['eps'],D['E'],D['y'],D['h'],D['la'],D['T'],D['X'];rh=D['rho'];pb=p**b
        print('# a',a,'rho',rho,'x',x,'b',b,'p^b',nstr(pb,3),'p^(b/2)',nstr(sqrt(pb),3),'zeta=p la-a h',nstr(la*p-a*h,3),'zeta/(b p^b)',nstr((la*p-a*h)/(b*pb),4))
        for kap,dy,dh,rp in pts5:
            k=p+mpf(kap)*eps;yp=y*(1+mpf(dy));hp=h+mpf(dh)*eps;rp=mpf(rp);lp=a*hp/sqrt(p);chi2=(k*k/p)**b;r=sqrt(p-k*k);s=1-k*k/p
            te=Tex(X,p,E,yp,k,hp,lp,rp);tr=Tred(a,rho,b,p,E,yp,k,hp,rp)
            out=['kap',kap,'T_ex-T_red',nstr(te-tr,3),'/(p^b+chi^2)',nstr((te-tr)/(pb+chi2),4),'/(b(p^b+chi2))',nstr((te-tr)/(b*(pb+chi2)),3),'/p^(b/2)',nstr((te-tr)/sqrt(pb),3)]
            if b<=2560:
                to=redold.Tred(a,rho,b,p,E,yp,k,hp,rp);out+=['닫힌식-rlib',nstr(to-tr,2)]
            # 행렬
            pts,gz,mu=pairdata(p,k,hp,lp,rp);Pr,F,own=Pred(a,rho,b,pts,[True,False]);Pe,_,_=Pex(a,rho,b,pts,[True,False])
            J=matrix(5,3);J[0,0]=1;J[1,0]=b;J[2,1]=1;J[4,2]=1   # 순서: f(tau), d_1 f(tau) (지름), d_2 f(tau) (= d_e), f(z), 접선 (z)
            # 접선 방향 부호: tbasis 는 (-z2, z1)/|z| = -xhat. d_x^ g(z) 의 부호를 맞춘다
            J[4,2]=-1
            res=Pe-Pr-J*Delg(rh,b,p,k)*J.T;lm=lmin(Pr)
            out+=['|P_ex-P_red-J Del J\'|/|P_ex-P_red|',nstr(opnorm(res)/opnorm(Pe-Pr),2),'|P_ex-P_red|/(b^3(p^b+chi2))',nstr(opnorm(Pe-Pr)/(b**3*(pb+chi2)),3),'lam_min/min(1/b,s^2)',nstr(lm/min(mpf(1)/b,s*s),3)]
            print('  '+' '.join(map(str,out)),flush=True)
