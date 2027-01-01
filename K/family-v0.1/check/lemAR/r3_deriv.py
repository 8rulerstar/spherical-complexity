"""R(i) 보충: (1) 일반 zeta 의 분해 Q(d,zeta) = sig_zeta + Q_c(d - e)  (R.3) 과 e 의 닫힌 꼴 (R.7), zeta 의 닫힌 꼴 (R.16), 참 자료 (zeta != 0) 에서의 차이,
(2) 오일러 자료 위에서 차이 D = T_ex - T_red 의 1, 2계 미분 (축척 변수 kappa, y', eta, rho' 에 대한 중심 차분),
(3) 가장자리 mu = 2 sqrt(V_a) 근처에서 Theta 의 미분의 차이가 sqrt(dV) 크기임."""
import sys
from rlib import *
from mpmath import inverse
def Qexact(X,p,E,yp,k,hp,lp,rp):
    pts,gz,mu=pairdata(p,k,hp,lp,rp);F=[];d=[]
    for x,val,g in((pts[0],E,[yp,mpf(0)]),(pts[1],hp,gz)):
        F.append((x,mpf(1),[mpf(0)]*2));d.append(val)
        for j in range(2):F.append((x,mpf(0),[mpf(int(j==i)) for i in range(2)]));d.append(g[j])
    S=matrix(6)
    for i in range(6):
        for j in range(6):S[i,j]=cov(X,F[i],F[j])
    d=matrix(d);return (d.T*lu_solve(S,d))[0]
a,rho,x=4,'.6','.45'
for b in(640,2560,10240,40960):
    D=setup(a,rho,x,b,extra=80);p,eps,E,y,h,la,T,X=D['p'],D['eps'],D['E'],D['y'],D['h'],D['la'],D['T'],D['X'];rh=D['rho'];pb=p**b;sp=sqrt(p)
    z0=la*p-a*h;va=(1-rh)*(a-1)
    print('# a',a,'rho',rho,'x',x,'b',b,'p^b',nstr(pb,3),'zeta_0/(b p^b)',nstr(z0/(b*pb),4),'(R.16) 상대 잔차',nstr((z0-rh*(b-a)*p**(b-1)*(D['t']+p*D['b0']/b))/z0,2))
    print(' (1) 분해 (R.3),(R.7) 의 잔차 / Q, 그리고 (T_ex(zeta) - T_red)/(b(p^b+chi^2))')
    for kap,dy,dh,rp,zf in(('0','0','0','0',1),('-.2','-.02','-.5','-.02',1),('.15','.03','-1','.03',1),('.15','.03','-1','.03',30),('.3','0','0','.02',1)):
        k=p+mpf(kap)*eps;yp=y*(1+mpf(dy));hp=h+mpf(dh)*eps;rp=mpf(rp);ze=z0*zf;lp=(a*hp+ze)/sp;r=sqrt(p-k*k);chi2=(k*k/p)**b
        Q=Qexact(X,p,E,yp,k,hp,lp,rp)
        pts,gz,mu=pairdata(p,k,hp,lp,rp);Pe,F,own=Pex(a,rho,b,pts,[True,False]);d=dvec(F,own,[E,hp],[[yp,mpf(0)],gz])
        e=ze/(b-a)*matrix([(k/p)**b,b*(k/p)**b,b*(k/p)**b*r/k,1,0]);sigz=ze**2*b/((b-a)**2*rh*pb);dd=d-e
        Q2=sigz+(dd.T*lu_solve(Pe,dd))[0]
        te=Tex(X,p,E,yp,k,hp,lp,rp);tr=Tred(a,rho,b,p,E,yp,k,hp,rp)
        print('   kap',kap,'zeta/zeta_0',zf,'잔차/Q',nstr((Q-Q2)/Q,2),'sig_zeta/(b p^b)',nstr(sigz/(b*pb),3),'(T_ex-T_red)/(b(p^b+chi2))',nstr((te-tr)/(b*(pb+chi2)),4),flush=True)
    print(' (2) 미분: D, 그리고 |dD|/|D|, |d2D|/|D| (변수: kappa, y\'/y, eta, rho\')')
    def Dfun(v):
        kap,dy,dh,rp=v;k=p+kap*eps;yp=y*(1+dy);hp=h+dh*eps;lp=a*hp/sp
        return Tex(X,p,E,yp,k,hp,lp,rp)-Tred(a,rho,b,p,E,yp,k,hp,rp)
    st=mpf(10)**-12
    for v0 in((mpf('-.2'),mpf('-.02'),mpf('-.5'),mpf('-.02')),(mpf('.15'),mpf('.03'),mpf(-1),mpf('.03'))):
        D0=Dfun(v0);o1=[];o2=[]
        for i in range(4):
            vp=list(v0);vm=list(v0);vp[i]+=st;vm[i]-=st;fp,fm=Dfun(vp),Dfun(vm)
            o1.append(nstr((fp-fm)/(2*st)/D0,4));o2.append(nstr((fp-2*D0+fm)/st**2/D0,4))
        vp=list(v0);vm=list(v0);vpm=list(v0);vmp=list(v0);vp[0]+=st;vp[3]+=st;vm[0]-=st;vm[3]-=st;vpm[0]+=st;vpm[3]-=st;vmp[0]-=st;vmp[3]+=st
        mixd=(Dfun(vp)+Dfun(vm)-Dfun(vpm)-Dfun(vmp))/(4*st*st)/D0
        print('   점',[nstr(t,3) for t in v0],'D/(b(p^b+chi2))',nstr(D0/(b*(pb+((p+v0[0]*eps)**2/p)**b)),4),'1계/D',o1,'2계/D',o2,'d_kap d_rho\'/D',nstr(mixd,4),'| R =',nstr(D['R'],4),flush=True)
    print(' (3) 가장자리: mu = 2 sqrt(V_a) + s dV. [Th_V\'(mu) - Th_Va\'(mu)] / sqrt(dV), 그리고 / dV. (값의 차 / dV)')
    Va=va*p**(a-2);V=X(2,p);dV=V-Va
    def dTh(Vv,m):
        return m/(2*Vv) if m<=2*sqrt(Vv) else (m-sqrt(m*m-4*Vv))/(2*Vv)
    for s in('0','.3','1','10','1e6'):
        m=2*sqrt(Va)+mpf(s)*dV;dd=dTh(V,m)-dTh(Va,m)
        print('   s',s,'dV',nstr(dV,3),'미분 차/sqrt(dV)',nstr(dd/sqrt(dV),4),'미분 차/dV',nstr(dd/dV,4),'값 차/dV',nstr((Th(V,m)-Th(Va,m))/dV,4),flush=True)
