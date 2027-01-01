"""v4b: W_red 의 닫힌 식 (식 (6.4)-(6.7)) 을 행렬로 직접 만든 W_red (lib3.Wmaker(reduced=True)) 와 대조하고,
(dY, s~) 좌표의 계수가 극한 (식 (6.8)) 으로 가는 것을 본다.
  Mj2 - T = K_W + l_sig sig - q_sig n^2 sig^2 + l_eta eta - q_eta eta^2 - (1/2) QQ(a_1, a_2),
  a_1 = (p/nu_eps)(Delta' - c_sig sig - c_h eta),  a_2 = a c^(a-1) p^(-a/2) (H_a + eps eta).
또 (R.5): P_ex - P_red = J Del_g J^T 의 닫힌 꼴."""
from lib3 import *
def coeffs(D,kap):
    a,b,rho,p,E,y,h,m,t,B,al,X,eps,n=D['a'],D['b'],D['rho'],D['p'],D['E'],D['y'],D['h'],D['m'],D['t'],D['B'],D['al'],D['X'],D['eps'],D['n']
    Ha0,Hg0,hg0,sd=ref_euler(D);th=(D['be']-D['b0'])/D['b0'];k=p+kap*eps;s=(p-k*k)/p;nue=(p-k*k)/eps;c=k/sqrt(p);ch=(k/p)**a
    S11,S12,S22=sig(a,al,s);s11,s12,s22=S11/s**2,S12/s**mpf('1.5'),S22/s;det=s11*(rho+s*s22)-s*s12**2
    Mq=matrix([[rho+s*s22,-s*s12],[-s*s12,s*s11]])/det
    g0=(y-a*E)/(b-a);gB=b*B/(rho*(b-a)**2);epsE=a*E/sqrt(B);csig=n*sqrt(B)/(eps*(b-a));Dl=(E-g0-ch*Ha0)/eps
    vol=log((p-k*k)/(X(1,mpf(1))*X(1,p)-X(1,k)**2))/2;hh=t*b*sd/p
    KW=1+vol+Th(B,y)-g0*g0*b/(2*rho)+Th(D['v'],D['la'])-Ha0**2/(2*al*p**a)+th/2*hg0**2+(1+th)*(hh*hh/2-hh*hg0)-D['T']
    lsig=n*n-gB*(n*n+1-n*epsE);qsig=gB/2-mpf(1)/4;leta=(1+th)*eps*(t*a/p-Ha0/(al*p**a));qeta=(1+th)*eps**2/(2*al*p**a)
    a0=matrix([p/nue*Dl,a*c**(a-1)*p**(-mpf(a)/2)*Ha0]);A=matrix([[-p/nue*csig,-p/nue*ch],[0,a*c**(a-1)*p**(-mpf(a)/2)*eps]])
    # Mj2 - T = KW - a0'Mq a0/2 + (l - A'Mq a0).z - z'(diag(2 qsig n^2, 2 qeta) + A'Mq A) z/2
    H=A.T*Mq*A;H[0,0]+=2*qsig*n*n;H[1,1]+=2*qeta;bb=matrix([lsig,leta])-A.T*Mq*a0
    val=KW-(a0.T*Mq*a0)[0]/2+(bb.T*inverse(H)*bb)[0]/2
    return dict(val=val,KW=KW,lsig=lsig,qsig=qsig,leta=leta,qeta=qeta,csig=csig,Dl=Dl,ch=ch,e5=lsig-leta*csig/ch,nue=nue)
for a,rho,b,tgt,what in((3,'.5',40960,0,'T'),(5,'.1',655360,0,'T'),(8,'.8',40960,.95,'n'),(3,'.5',10**7,0,'T')):
    D=setup(a,rho,b,tgt,what,extra=70);L=lim0(a,rho);w,t0,va=L['w'],L['t0'],L['va'];eps,R,n=D['eps'],D['R'],D['n'];Wr,_=Wmaker(D,True);mx=0;out=[]
    for kap in('-.25','-.1','0','.1','.2'):
        kp=mpf(kap);C=coeffs(D,kp);mx=max(mx,abs(C['val']-Wr(kp)));nu=1-2*kp;A_=mpf(1)/2-(1+w)*kp/w
        out.append('kap %s: K_W-(log nu/2+w/4) %s, l_eta+t0 %s, c_sig-1/t0 %s, Delta\'-va t0 A %s, e5/eps %s, q_eta/eps %s, q_sig-1/4 %s'%(kap,mp.nstr((C['KW']-log(nu)/2-w/4)*R,3),mp.nstr((C['leta']+t0)*R,3),mp.nstr((C['csig']-1/t0)*R,3),mp.nstr((C['Dl']-va*t0*A_)*R,3),mp.nstr(C['e5']/eps,3),mp.nstr(C['qeta']/eps,3),mp.nstr(C['qsig']-mpf(1)/4,2)))
    print('a',a,'rho',rho,'b',b,'n',mp.nstr(n,4),'R',mp.nstr(R,4),'| max|W_red(식) - W_red(행렬)| =',mp.nstr(mx,2),'| 계수 오차 x R (e5, q_eta 는 /eps):');print('   '+'\n   '.join(out),flush=True)
    # (R.5)
    for kap in('-.2','.2'):
        k=D['p']+mpf(kap)*eps;M=pair_mats(D,k);r=M['r'];p=D['p'];rho_=D['rho'];chi2=M['chi']**2;sp=sqrt(p)
        Dg=matrix([[-rho_/b*chi2,-rho_*chi2*r/k,rho_*k**(b-1)*r/sp],[0,-rho_*b*chi2*r*r/k**2,rho_*k**(b-2)*(-k*k+(b-1)*r*r)/sp],[0,0,rho_*p**(b-1)]])
        for i in range(3):
            for j in range(i):Dg[i,j]=Dg[j,i]
        J=matrix([[1,0,0],[b,0,0],[0,1,0],[0,0,0],[0,0,1]]);df=M['Pex']-M['Pred']-J*Dg*J.T
        print('   (R.5) kap',kap,': |P_ex - P_red - J Del_g J^T| / |P_ex - P_red| =',mp.nstr(max(abs(x) for x in df)/max(abs(x) for x in (M['Pex']-M['Pred'])),2))
