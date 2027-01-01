"""gapK 공통. 33-family/fp3/lib3.py 를 읽기 전용으로 불러 쓴다. 복소 kappa 를 받는다."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'fp3')
from lib3 import *
from mpmath import mpc,fabs,pi,cos,sin
D0=mpf(1)/40          # Omega 의 두께
def omega_pts(nb=10):
    """Omega = {dist(kappa,[-1/4,1/4]) <= 1/40} 의 경계 표본 + 실수 점."""
    q=mpf(1)/4;P=[]
    for i in range(nb):
        x=-q+2*q*i/(nb-1);P+=[mpc(x,D0),mpc(x,-D0),mpc(x,0)]
    for j in range(1,6):
        th=pi*j/6-pi/2;P+=[q+D0*mpc(cos(th),sin(th)),-q-D0*mpc(cos(th),sin(th))]
    return P
def geo(D,kap):
    eps,p=D['eps'],D['p'];k=p+kap*eps;nue=1-2*kap-eps*(1-kap)**2;return k,nue,sqrt(eps*nue),eps*nue/p
def closed(D,kap):
    """K.md 표 1, 2 의 닫힌 식: P_a, P_g (-> P_red), Del = P_ex - P_red, eps_v."""
    a,b,rho,al,p=D['a'],D['b'],D['rho'],D['al'],D['p'];k,nue,r,s=geo(D,kap);sp=sqrt(p);Pa=matrix(5)
    Pa[0,0]=al;Pa[0,1]=al*a;Pa[1,1]=al*a*a;Pa[2,2]=al*a;Pa[3,3]=al*p**a;Pa[4,4]=al*a*p**(a-1)
    Pa[0,3]=al*k**a;Pa[0,4]=al*a*k**(a-1)*r/sp;Pa[1,3]=al*a*k**a;Pa[1,4]=al*a*a*k**(a-1)*r/sp
    Pa[2,3]=al*a*k**(a-1)*r;Pa[2,4]=al*a*k**(a-2)*(-k*k+(a-1)*r*r)/sp
    for i in range(5):
        for j in range(i):Pa[i,j]=Pa[j,i]
    Pg=matrix(5);Pg[0,0]=rho/b;Pg[0,1]=Pg[1,0]=rho;Pg[1,1]=rho*b;Pg[2,2]=rho
    chi2=(k*k/p)**b;Dg=matrix(3)
    Dg[0,0]=-rho/b*chi2;Dg[0,1]=Dg[1,0]=-rho*chi2*r/k;Dg[0,2]=Dg[2,0]=rho*k**(b-1)*r/sp
    Dg[1,1]=-rho*b*chi2*r*r/(k*k);Dg[1,2]=Dg[2,1]=rho*k**(b-2)*(-k*k+(b-1)*r*r)/sp;Dg[2,2]=rho*p**(b-1)
    J=matrix([[1,0,0],[b,0,0],[0,1,0],[0,0,0],[0,0,1]]);sd=sqrt(rho/b*p**b)
    ev=sd*(k/p)**b*matrix([1,b,b*r/k,0,0])
    return dict(Pa=Pa,Pred=Pa+Pg,Del=J*Dg*J.T,ev=ev,chi2=chi2,sd=sd,k=k,nue=nue,r=r,s=s)
def sig3(D,s):
    a,al=D['a'],D['al']
    return al*(1-(1-s)**a-a*s*(1-s)**(a-1))/s**2,al*a*(a-1)*(1-s)**(a-mpf(3)/2),al*a*(1-a*s*(1-s)**(a-1)-(1-s)**(a-2)*(1-a*s)**2)/s
def base(D):
    """kappa 에 무관한 양들 (P3 2절, 6절)."""
    a,b,p,E,y,B,rho,al,eps,t,m=D['a'],D['b'],D['p'],D['E'],D['y'],D['B'],D['rho'],D['al'],D['eps'],D['t'],D['m']
    n=D['n'];Ha0,Hg0,hg0,sd=ref_euler(D);th=(D['be']-D['b0'])/D['b0'];g0=(y-a*E)/(b-a)
    gB=b*B/(rho*(b-a)**2);nepsE=n*a*E/sqrt(B);cs=n*sqrt(B)/(eps*(b-a))
    Q=dict(n=n,S=1/n**2,Ha0=Ha0,Hg0=Hg0,hg0=hg0,sd=sd,th=th,g0=g0,gB=gB,nepsE=nepsE,cs=cs,
      lsig=n*n-gB*(n*n+1-nepsE),qsig=gB/2-mpf(1)/4,leta=(1+th)*eps*(t*a/p-Ha0/(al*p**a)),qeta=(1+th)*eps**2/(2*al*p**a),
      D0=(E-D['h'])/eps-g0/eps,om=1/D['R'])
    return Q
def volred(D,kap):
    k,nue,r,s=geo(D,kap);p,rho,a=D['p'],D['rho'],D['a'];A=lambda q:(1-rho)*q**(a-1);return log((p-k*k)/(A(p)-A(k)**2))/2
def volex(D,kap):
    k,nue,r,s=geo(D,kap);p,X=D['p'],D['X'];return log((p-k*k)/(X(1,p)-X(1,k)**2))/2
def quad(D,kap,reduced=False):
    """Mj - T = K0 + lin.z - z^T H z/2,  z = (y', H_a, hg). 행렬로 직접."""
    a,b,p,E,y,B,v,X,t,m,al,rho=D['a'],D['b'],D['p'],D['E'],D['y'],D['B'],D['v'],D['X'],D['t'],D['m'],D['al'],D['rho'];la=D['la']
    th=(D['be']-D['b0'])/D['b0'];ap=X(1,p);Ha0,Hg0,hg0,sd=ref_euler(D);dJ=m-y/(2*B);Jy=Th(B,y)-y*y/(4*B)
    lin=matrix([dJ,(1+th)*t*a/p,(1+th)*t*b*sd/p]);e0=matrix([E,0,0,0,0,0])
    Cc=1+Jy-dJ*y+(1+th)*(Th(v,la)-t*la)+th*(mpf(1)/2+log(p/ap)/2)-D['T']
    k=p+kap*D['eps'];M=pair_mats(D,k)
    if reduced:
        Si=matrix(6);Pi=inverse(M['Pred'])
        for i in range(5):
            for j in range(5):Si[i,j]=Pi[i,j]
        Si[5,5]=1;Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,0],[0,0,0],[0,0,1]]);vol=volred(D,kap)
    else:
        Si=inverse(M['S6']);Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,sd],[0,0,0],[0,0,(b-a)*sd]]);vol=volex(D,kap)
    H=Dm.T*Si*Dm;H[0,0]-=1/(2*B);H[1,1]+=th/(al*p**a);H[2,2]+=th
    return Cc+vol-(e0.T*Si*e0)[0]/2,lin-Dm.T*Si*e0,H
def cv(K0,lin,H):return K0+(lin.T*inverse(H)*lin)[0]/2
def pivec(D,Q,kap):
    """계수 벡터 pi(kappa) (K.md 표 3) 16개."""
    a,p,eps,al,rho=D['a'],D['p'],D['eps'],D['al'],D['rho'];k,nue,r,s=geo(D,kap);ch=(k/p)**a;n=Q['n'];cs=Q['cs']
    KW=(1+volred(D,kap)+Th(D['B'],D['y'])+(1+Q['th'])*(Th(D['v'],D['la'])+D['t']*(a*Q['Ha0']/p-D['la']))-Q['g0']**2*D['b']/(2*rho)
        -(1+Q['th'])*Q['Ha0']**2/(2*al*p**a)+Q['th']*(mpf(1)/2+log(p/D['X'](1,p))/2)-D['T'])
    a2c=a*k**(a-1)*p**(mpf(1)/2-a);Dp=(D['E']-Q['g0']-ch*Q['Ha0'])/eps;s11,s12,s22=sig3(D,s)
    return [KW,(Q['lsig']-Q['leta']*cs/ch)/n,Q['leta']/ch,Q['qsig'],Q['qeta']/ch**2,Q['qeta']*cs/(n*ch**2),Q['qeta']*cs**2/(n*ch)**2,
            p/nue,Dp,a2c*Q['Ha0'],a2c*eps/ch,a2c*eps*cs/(n*ch),s,s11,s12,s22]
def pivec0(a,rho,kap):
    L=lim0(a,rho);w,t0,va=L['w'],L['t0'],L['va'];nu=1-2*kap;A=mpf(1)/2-(1+w)*kap/w
    return [log(nu)/2+w/4,0,-t0,mpf(1)/4,0,0,0,1/nu,va*t0*A,(1+w)/t0,0,0,0,va/2,va,2*va]
def Pi(pv,rho,dY,st):
    """Mj_red - T 의 (dY, s~) 부분 (hg 부분 제외)."""
    KW,c1,c2,q4,q5,q6,q7,p8,Dp,p10,p11,p12,s,s11,s12,s22=pv
    a1=p8*(Dp-st);a2=p10+p11*st-p12*dY
    QQ=((rho+s*s22)*a1*a1-2*s*s12*a1*a2+s*s11*a2*a2)/(s11*(rho+s*s22)-s*s12**2)
    return KW+c1*dY+c2*st-q4*dY*dY-(q5*st*st-2*q6*st*dY+q7*dY*dY)-QQ/2
def cvPi(pv,rho):
    """Pi 의 (dY, s~) 임계값. 이차식이므로 값 6개로 계수를 정확히 뽑는다."""
    f=lambda x,y:Pi(pv,rho,mpf(x),mpf(y));K0=f(0,0);fx,fmx,fy,fmy,fxy=f(1,0),f(-1,0),f(0,1),f(0,-1),f(1,1)
    cx=(fx-fmx)/2;cy=(fy-fmy)/2;hxx=-(fx+fmx-2*K0);hyy=-(fy+fmy-2*K0);hxy=-(fxy-K0-cx-cy+hxx/2+hyy/2)
    H=matrix([[hxx,hxy],[hxy,hyy]]);c=matrix([cx,cy]);return K0+(c.T*inverse(H)*c)[0]/2,H,c
CASES=[(3,'.5'),(5,'.1'),(8,'.8')]
PTS=[(40960,0,'T'),(40960,.95,'n'),(655360,0,'T'),(655360,.95,'n')]
