"""P2 공통 함수. 33-family 의 e1check (common.py, red3.py), e1proof (e1lib.py), lemAR (rlib.py), t0end (tc.py) 를 읽기만 한다 (import).
- setup_eps: eps 를 직접 주는 자료 (common.setup 과 같은 정밀도 규칙).
- brute: 정의에서 직접 (z 자료를 조건으로 한 8x8 공분산) 대칭 블록을 만든다. model = 'ex' (정확한 모형) 또는 'red' (축소 모형).
- delta_formulas: P2.md (4.6)-(4.9) 의 닫힌 꼴 (alpha, beta, beta0, 섭동 Delta+, Delta0, 평균의 차).
- L2closed: 대칭 축소로 얻은 정확한 L2 의 닫힌 꼴 (P2.md (1.9))."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R_=_ROOT
for d in('e1check','e1proof','lemAR','t0end'):sys.path.insert(0,R_+d)
from common import *
from common import G as Gc
from red3 import L2red,kern
from identities import cov
from mpmath import mp,mpf,mpc,sqrt,log,exp,expm1,matrix,lu_solve,inverse,fabs,norm,nstr,pi
def dot(u,w):return sum(a*b for a,b in zip(u,w))
def mono(coef,deg):
    def f(j,q):
        w=coef
        for i in range(j):w=w*(deg-i)
        return w*q**(deg-j)
    return f
def setup_eps(a,rho,b,eps,extra=80):
    mp.dps=40;eps=mpf(eps);R=b*eps;mp.dps=int(float(R)/2.3)*2+extra
    X=mix(a,rho,b);p=1-eps;D=data(X,p);x=eps*sqrt(mpf(b))
    D.update(X=X,eps=eps,p=p,a=a,b=b,rho=mpf(rho),x=x,R=b*eps,B=X(2,mpf(1)),v=X(2,p))
    D['n']=D['m']*sqrt(D['B']);D['w']=D['t']**2*D['v'];D['one']=K(X,[[sqrt(p)]],[D['h']],[D['la']])
    return D
def geom3(D,c):
    p,eps=D['p'],D['eps'];q=p+eps*c;sp=sqrt(p);s=sqrt(eps);co=sqrt((1+c)/2);si=sqrt((1-c)/2)
    tau=[sp,s*co,s*si];tau2=[sp,s*co,-s*si];s1=sqrt(1-q*q)
    t1=[(u-q*w)/s1 for u,w in zip(tau2,tau)];t2=[(u-q*w)/s1 for u,w in zip(tau,tau2)]
    n=[tau[1]*tau2[2]-tau[2]*tau2[1],tau[2]*tau2[0]-tau[0]*tau2[2],tau[0]*tau2[1]-tau[1]*tau2[0]];n=[u/s1 for u in n]
    return dict(q=q,sp=sp,s=s,co=co,si=si,tau=tau,tau2=tau2,s1=s1,t1=t1,t2=t2,n=n,sig=sqrt((1-q)/(1+q)),nu=sqrt(eps*(1+c)/(1+q)))
Z3=lambda:[mpf(0)]*3
def E3(j):return [mpf(int(j==k)) for k in range(3)]
def cc(xa,xg,X,Y):
    """범함수 X = (a 쪽 범함수 또는 None, g 쪽 범함수 또는 None) 의 N 공분산."""
    r=mpf(0)
    if X[0] is not None and Y[0] is not None:r+=cov(xa,X[0],Y[0])
    if X[1] is not None and Y[1] is not None:r+=cov(xg,X[1],Y[1])
    return r
def brute(D,c,model='ex',onept=False):
    """z 자료를 조건으로 한 (f_a, g, t 미분, n 미분) 의 공분산을 정의에서 직접. 반환: Sig+ (또는 Sig0), v, Qz, 대칭 잔차."""
    a,b,rho,p,eps=D['a'],D['b'],D['rho'],D['p'],D['eps'];xa=mono((1-rho)/a,a);xg=mono(rho/b,b);g=geom3(D,c);sp=g['sp']
    h,la,E,y=D['h'],D['la'],D['E'],D['y'];F=(b*E-y)/(b-a);gg=(y-a*E)/(b-a);z=[sp,mpf(0),mpf(0)]
    def fun(x,dirs):
        L=[((x,mpf(1),Z3()),None),(None,(x,mpf(1),Z3()))]
        for w in dirs:L.append(((x,mpf(0),w),(x,mpf(0),w)))
        return L
    if onept:
        tau=[sp,g['s'],mpf(0)];e=[sqrt(eps),-sp,mpf(0)];Xs=fun(tau,[e]);dat=[F,gg,mpf(0)];k=3
    else:
        Xs=fun(g['tau'],[g['t1'],g['n']])+fun(g['tau2'],[g['t2'],g['n']]);dat=[F,gg,mpf(0),mpf(0)]*2;k=4
    if model=='ex':
        Zs=[((z,mpf(1),Z3()),(z,mpf(1),Z3()))]+[((z,mpf(0),E3(j)),(z,mpf(0),E3(j))) for j in range(3)];dz=[h,la*sp,mpf(0),mpf(0)]
    else:
        Zs=[((z,mpf(1),Z3()),None)]+[((z,mpf(0),E3(j)),None) for j in(1,2)];dz=[h,mpf(0),mpf(0)]
        Xs=[(X[0],X[1]) for X in Xs]
    nx,nz=len(Xs),len(Zs);Cxx=matrix(nx);Cxz=matrix(nx,nz);Czz=matrix(nz)
    for i in range(nx):
        for j in range(nx):Cxx[i,j]=cc(xa,xg,Xs[i],Xs[j])
        for j in range(nz):Cxz[i,j]=cc(xa,xg,Xs[i],Zs[j]) if model=='ex' else cc(xa,xg,(Xs[i][0],None),Zs[j])
    for i in range(nz):
        for j in range(nz):Czz[i,j]=cc(xa,xg,Zs[i],Zs[j])
    dzv=matrix(dz);sol=lu_solve(Czz,dzv);Qz=(dzv.T*sol)[0];Sc=Cxx-Cxz*inverse(Czz)*Cxz.T;mean=Cxz*sol
    vv=matrix(dat)-mean
    if onept:return Sc,vv,Qz,mpf(0),(vv.T*lu_solve(Sc,vv))[0]
    S11=Sc[0:4,0:4];S12=Sc[0:4,4:8];S22=Sc[4:8,4:8]
    res=max(norm(S11-S22,1),norm(S12-S12.T,1),norm(vv[0:4,0]-vv[4:8,0],1))
    Q8=(vv.T*lu_solve(Sc,vv))[0]
    return S11+S12,vv[0:4,0],Qz,res,Q8
def vol(D,c,model):
    """부피 항 (1/2) log(1-c^2) - (1/2) log(1-kap^2)."""
    a,b,rho,p,eps=D['a'],D['b'],D['rho'],D['p'],D['eps'];q=p+eps*c;Ap=(1-rho)*p**(a-1);xq=(1-rho)*q**(a-1)+rho*q**(b-1)
    ap=Ap+(rho*p**(b-1) if model=='ex' else 0);kap=(xq-ap)/(1-ap)
    return log(1-c*c)/2-log(1-kap*kap)/2
def delta_formulas(D,c):
    """(4.6)-(4.9): alpha, beta, beta0 (순서 0, 1, t, n) 과 Delta+, dv. 한 점: alpha0, beta0, ... (순서 0, 1, e)."""
    a,b,rho,p,eps=D['a'],D['b'],D['rho'],D['p'],D['eps'];g=geom3(D,c);sp,s,co,si,s1,sig,nu=[g[k] for k in('sp','s','co','si','s1','sig','nu')]
    Ap=(1-rho)*p**(a-1);eta=rho*p**(b-1);ap=Ap+eta;h,la=D['h'],D['la'];zeta=p*la-a*h;g0=zeta/(b-a)
    nn=2*sp*s*si/s1
    al=[2*Ap*s*co,mpf(0),2*Ap*a*sig*s*co,2*Ap*(-(a-1)*nu*s*co/sp+nn)]
    be=[mpf(0),2*eta*s*co,2*eta*b*sig*s*co,2*eta*(-(b-1)*nu*s*co/sp+nn)]
    b0=[mpf(0),2*sqrt(rho/b)*p**(mpf(b)/2),2*sqrt(rho*b)*p**(mpf(b)/2)*sig,-2*sqrt(rho*b)*p**(mpf(b-1)/2)*nu]
    def mk(al,be,b0,half):
        k=len(al);M=matrix(k)
        for i in range(k):
            for j in range(k):
                M[i,j]=half*(-b0[i]*b0[j]-((al[i]*be[j]+be[i]*al[j]+be[i]*be[j])/ap-al[i]*al[j]*eta/(Ap*ap)))
        return M
    Dp=mk(al,be,b0,mpf(1)/2);dv=matrix([g0,-g0,-zeta*sig,zeta*nu/sp])
    al0=[Ap*s,mpf(0),Ap*((a-1)*eps/sp-sp)];be0=[mpf(0),eta*s,eta*((b-1)*eps/sp-sp)]
    b00=[mpf(0),sqrt(rho/b)*p**(mpf(b)/2),sqrt(rho*b)*p**(mpf(b-1)/2)*sqrt(eps)]
    D0=mk(al0,be0,b00,mpf(1));dv0=matrix([g0,-g0,-zeta*sqrt(eps)/sp])
    return dict(Dp=Dp,dv=dv,D0=D0,dv0=dv0,al=al,be=be,b0=b0,zeta=zeta,g0=g0,eta=eta)
def L2closed(D,c,model='ex',parts=False):
    """(1.9): L2 = 부피 항 + Q0 - Qt. model='red' 는 red3 의 닫힌 꼴, 'ex' 는 그것에 (4.6)-(4.9) 의 섭동을 더한 것."""
    q=D['p']+D['eps']*c;_,Q0,Qt,S,v,S0,v0=L2red(D,q,parts=True)
    if model=='ex':
        d=delta_formulas(D,c);S=S+d['Dp'];v=v+d['dv'];S0=S0+d['D0'];v0=v0+d['dv0']
        Q0=(v0.T*lu_solve(S0,v0))[0];Qt=(v.T*lu_solve(S,v))[0]
    r=vol(D,c,model)+Q0-Qt
    if parts:return r,S,v,S0,v0,Q0,Qt
    return r
def Nt(r):return 1-exp(-r)+2*r*exp(-r)
def Db(r):return 1-exp(-2*r)+2*r*exp(-r)
def Dfun(r):return exp(-r)*(1-exp(-r))/Db(r)
def scale4(D,c,S,v):
    """새 축척 Dg = diag(eps, b^(-1/2), sqrt(N_t(r)), 1) ((2.9))."""
    r=(1-c)*D['R'];d=sqrt(Nt(r));dg=[D['eps'],1/sqrt(mpf(D['b'])),d,mpf(1)];St=matrix(4);vt=matrix(4,1)
    for i in range(4):
        vt[i]=v[i]/dg[i]
        for j in range(4):St[i,j]=S[i,j]/(dg[i]*dg[j])
    return St,vt,dg
def S0ref(D,c,S):
    """기준 행렬 (2.10)."""
    rho=D['rho'];r=(1-c)*D['R'];d=sqrt(Nt(r));M=matrix(4);M[0,0]=S[0,0]/D['eps']**2
    M[1,1]=rho*(1+exp(-r));M[1,2]=M[2,1]=rho*exp(-r)*sqrt(2*r)/d;M[2,2]=rho;M[3,3]=rho*(1+exp(-r))
    return M
def Bfun(c,w):return log(1-c*c)/2+w/2*c*c/(1+c*c)
def Gfun(c,w,R,n):
    r=(1-c)*R;return Bfun(c,w)-log(1-exp(-2*r))/2+(n+1/n)**2*Dfun(r)
def Tlim(n,R,w):return log(R)/2-mpf(1)/2-1/(2*n*n)-log(n)-w/4
def om(n):return 1/(4*n*n)+log(n)-n*n/4
def opn(M):
    """작은 행렬의 2-노름 상계 (프로베니우스)."""
    return sqrt(sum(abs(M[i,j])**2 for i in range(M.rows) for j in range(M.cols)))
