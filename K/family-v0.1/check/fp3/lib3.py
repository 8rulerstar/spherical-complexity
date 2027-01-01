"""fp3 공통. 자료는 e1check/common.py 의 고친 판 (u 를 정밀도만큼 푼다). 닫힌 꼴 T_red, 쌍대 상계는 lemDC/dc_lib.py 의 함수를 그대로 쓴다 (읽기 전용)."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R0=_ROOT
sys.path.insert(0,R0+'lemDC');sys.path.insert(0,R0+'e1check');sys.path.insert(0,R0)
import common as CM
import dc_lib as DC
from dc_lib import Th1,Th,dTh,sig,parts,Tred,psi,dual,mix
from mpmath import mp,mpf,sqrt,log,exp,matrix,inverse,findroot
def ua(a):
    th=mpf(1)/a;F=lambda u:-log(u)-(1-u)-th*(1-u)**2/u;lo,hi=mpf(10)**-12,th/(1-th)
    for _ in range(int(mp.prec)+40):
        c=(lo+hi)/2
        if F(c)<0:lo=c
        else:hi=c
    return lo
def lim0(a,rho):
    rho=mpf(rho);u=ua(a);w=u*(a-1);t0=sqrt(u/(1-rho));va=(1-rho)*(a-1)
    return dict(u=u,w=w,t0=t0,va=va,h0=(1+w)/(a*t0),L0=sqrt(w)+1/sqrt(w))
def setup_eps(a,rho,b,eps,extra=60,setdps=True):
    """자료 한 벌 (eps 지정). 정밀도는 R = b eps 에 맞춘다."""
    if setdps:mp.dps=int(float(b)*float(eps)/2.3)*2+extra
    eps=mpf(eps);X=mix(a,rho,b);p=1-eps;D=CM.data(X,p);rho=mpf(rho)
    D.update(a=a,rho=rho,b=b,eps=eps,p=p,X=X,al=(1-rho)/a,B=X(2,mpf(1)),v=X(2,p),va=(1-rho)*(a-1),V=(1-rho)*(a-1)*p**(a-2),R=b*eps)
    D['x']=eps*sqrt(mpf(b));D['n']=D['m']*sqrt(D['B']);D['w']=D['t']**2*D['v'];return D
def eps_for(a,rho,b,target,what='n'):
    """가까운 가지 (R >= 1) 에서 n = target 또는 T = target 인 eps. float 이분법 (정밀도 30)."""
    mp.dps=30;X=mix(a,rho,b)
    def f(e):
        D=CM.data(X,1-mpf(e));return (D['m']*sqrt(X(2,mpf(1))) if what=='n' else D['T'])-target
    lo=1.0/b;hi=3.0/b**.5
    while f(hi)<0:hi*=1.3
    while f(lo)>0:lo/=1.5
    for _ in range(90):
        c=(lo+hi)/2
        if f(c)<0:lo=c
        else:hi=c
    return mpf(lo+hi)/2
def setup(a,rho,b,target,what='n',extra=60):
    e=eps_for(a,rho,b,target,what);return setup_eps(a,rho,b,e,extra)
# ---- 정확한 쌍 (tau, z) 의 오일러 좌표 (P3.md 4절) ----
from identities import cov as _cov
from mpmath import eigsy,norm
class Pure:
    """공분산 함수 c q^d 와 그 미분."""
    def __init__(s,c,d):s.c=mpf(c);s.d=d
    def __call__(s,j,q):
        w=s.c
        for i in range(j):w=w*(s.d-i)
        return w*q**(s.d-j)
def pair_frames(D,k):
    p=D['p'];r=sqrt(p-k*k);tau=[mpf(1),mpf(0)];z=[k,r];e=[mpf(0),mpf(1)];xh=[r/sqrt(p),-k/sqrt(p)];O=[mpf(0),mpf(0)];a=D['a']
    return [(tau,mpf(1),O),(tau,mpf(0),tau),(tau,mpf(0),e),(z,mpf(1),O),(z,mpf(0),xh),(z,-mpf(a),z)],r
def covm(xi,F):return matrix([[_cov(xi,x,y) for y in F] for x in F])
def pair_mats(D,k):
    """S6 (오일러 좌표의 정확한 공분산), P_ex, P_red, sd, eps_v."""
    a,b,rho,p,al=D['a'],D['b'],D['rho'],D['p'],D['al'];F,r=pair_frames(D,k);S6=covm(D['X'],F)
    P=S6[0:5,0:5];C=S6[0:5,5];Pex=P-C*C.T/S6[5,5]
    Pa=covm(Pure(al,a),F[:5]);Pg=covm(Pure(rho/b,b),F[:3]);Pred=Pa.copy()
    for i in range(3):
        for j in range(3):Pred[i,j]+=Pg[i,j]
    sd=sqrt(rho/b*p**b);ev=sd*(k/p)**b*matrix([1,b,b*r/k,0,0])
    return dict(S6=S6,Pex=Pex,Pred=Pred,sd=sd,ev=ev,r=r,chi=(k*k/p)**(mpf(b)/2))
def Tex(D,k,yp,hp,lp,rp,M=None):
    """정확한 쌍 지수 T(E,y',k,h',l',rho') ([E] 2절). 오일러 좌표의 6x6 으로."""
    M=M or pair_mats(D,k);a,p,X=D['a'],D['p'],D['X'];r=M['r']
    d=matrix([D['E'],yp,0,hp,rp,sqrt(p)*lp-a*hp]);Q=(d.T*inverse(M['S6'])*d)[0];mu=lp/sqrt(p)-k*rp/(sqrt(p)*r)
    return 1+Th(D['B'],yp)+Th(D['v'],mu)+log((p-k*k)/(X(1,mpf(1))*X(1,p)-X(1,k)**2))/2-Q/2,mu,Q
def ref_euler(D):
    """기준 자료의 오일러 좌표: H_g = (p la - a h)/(b-a), H_a = h - H_g, hg = H_g/sd."""
    a,b,p=D['a'],D['b'],D['p'];Hg=(p*D['la']-a*D['h'])/(b-a);sd=sqrt(D['rho']/b*p**b);return D['h']-Hg,Hg,Hg/sd,sd
# ---- 라그랑주 상계 W (P3.md 6절). 오일러 좌표 zeta = (y', H_a, hg). ----
def Wmaker(D,reduced=False):
    a,b,p,E,y,h,B,v,X,t,m,al,rho=D['a'],D['b'],D['p'],D['E'],D['y'],D['h'],D['B'],D['v'],D['X'],D['t'],D['m'],D['al'],D['rho'];la=D['la']
    th=(D['be']-D['b0'])/D['b0'];ap=X(1,p);Ha0,Hg0,hg0,sd=ref_euler(D);dJ=m-y/(2*B);Jy=Th(B,y)-y*y/(4*B)
    lin=matrix([dJ,(1+th)*t*a/p,(1+th)*t*b*sd/p]);e0=matrix([E,0,0,0,0,0])
    Cc=1+Jy-dJ*y+(1+th)*(Th(v,la)-t*la)+th*(mpf(1)/2+log(p/ap)/2)-D['T']
    def W(kap,full=False):
        k=p+kap*D['eps'];M=pair_mats(D,k)
        if reduced:
            Si=matrix(6);Pi=inverse(M['Pred'])
            for i in range(5):
                for j in range(5):Si[i,j]=Pi[i,j]
            Si[5,5]=1;Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,0],[0,0,0],[0,0,1]])
        else:
            Si=inverse(M['S6']);Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,sd],[0,0,0],[0,0,(b-a)*sd]])
        H=Dm.T*Si*Dm;H[0,0]-=1/(2*B);H[1,1]+=th/(al*p**a);H[2,2]+=th
        bb=lin-Dm.T*Si*e0;zs=inverse(H)*bb
        val=Cc+log((p-k*k)/(X(1,mpf(1))*ap-X(1,k)**2))/2-(e0.T*Si*e0)[0]/2+(bb.T*zs)[0]/2
        return (val,zs,H) if full else val
    return W,matrix([y,Ha0,hg0])
