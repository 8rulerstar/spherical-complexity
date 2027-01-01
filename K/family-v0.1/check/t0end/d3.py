"""(C3) 증명 쪽 양의 x 의존: 쌍대 상계 Psi_eps(kappa) (DC.md 3절) 와 U0 의 라그랑주 상계 W(kappa) (DC.md 4절) 를 T = 0 점과 n 고정 점에서.
인자: a rho b [점 목록].  출력: (Psi_eps - psi)(-.2), (+.2) 와 그것 / eps, eps C_h, sqrt(eps) C_r, W''(0) - psi''(0), max_{|kappa|<=.2} W/kappa^2."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'lemDC')
from tc import *
import dc_lib,red
from dc_lib import dual,psi,Th
a=int(sys.argv[1]);rho=sys.argv[2];b=int(sys.argv[3]);PTS=(sys.argv[4] if len(sys.argv)>4 else 'T0,T.1,n.8,n.95').split(',')
def Wfun(D):   # lemDC/s4_contact.py 의 Wfun 그대로
    a,p,E,y,h,B,v,X,t,m=D['a'],D['p'],D['E'],D['y'],D['h'],D['B'],D['v'],D['X'],D['t'],D['m'];la=D['la'];l=sqrt(p)*la
    th=(D['be']-D['b0'])/D['b0'];ap=X(1,p)
    Nq=inverse(matrix([[X(0,p),p*ap],[p*ap,p*ap+p*p*v]]));J=matrix([[0,1,0],[0,0,sqrt(p)]]);NQ=J.T*Nq*J
    Jy=Th(B,y)-y*y/(4*B);dJ=m-y/(2*B)
    C0=1+Jy-dJ*y+(1+th)*(Th(v,la)-t*la)+th*(mpf(1)/2+log(p/ap)/2)-D['T'];l0=matrix([dJ,0,(1+th)*t/sqrt(p)])
    def W(kap):
        k=p+kap*D['eps'];r=sqrt(p-k*k);z=(k,r);pts=[(mpf(1),mpf(0)),z];Lx=[(q,i) for q in pts for i in(-1,0,1)]
        Si=inverse(matrix([[red.cov(X,q,i,ww,j) for ww,j in Lx] for q,i in Lx]));zh=(k/sqrt(p),r/sqrt(p))
        Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,0],[0,0,zh[0]],[0,0,zh[1]]]);e0=matrix([E,0,0,0,0,0])
        H=Dm.T*Si*Dm+th*NQ;H[0,0]-=1/(2*B);bb=l0-Dm.T*Si*e0;zs=inverse(H)*bb
        return C0+log((p-k*k)/(X(1,mpf(1))*ap-X(1,k)**2))/2-(e0.T*Si*e0)[0]/2+(bb.T*zs)[0]/2
    return W
X=mix(a,rho,b)
for tag in PTS:
    eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
    if eps is None:continue
    setdps(b,eps,90,2);p=1-eps;D=data(X,p);r_=mpf(rho)
    D.update(a=a,rho=r_,b=b,eps=eps,p=p,X=X,al=(1-r_)/a,B=X(2,mpf(1)),v=X(2,p),va=(1-r_)*(a-1),V=(1-r_)*(a-1)*p**(a-2))
    n=D['m']*sqrt(D['B']);w=D['t']**2*D['v'];out=[]
    for kap in('-.2','.2'):
        kp=mpf(kap);P,Ch,Cr=dual(D,p+kp*eps);d=P-psi(w,kp);out.append('kap %s: Psi %s psi %s 차/eps %s epsC_h %s sqrt(eps)C_r %s'%(kap,mp.nstr(P,5),mp.nstr(psi(w,kp),5),mp.nstr(d/eps,4),mp.nstr(eps*Ch,4),mp.nstr(sqrt(eps)*Cr,4)))
    W=Wfun(D);dd=mpf(10)**-8;w0=W(mpf(0));d2=(W(dd)-2*w0+W(-dd))/dd**2
    mx=max((W(mpf(s))/mpf(s)**2,s) for s in '-.2 -.15 -.1 -.05 -.01 .01 .05 .1 .15 .2'.split())
    print('a %d rho %s b %d %s n %s eps %s R %s | %s | W(0) %s W\'\'(0) %s psi\'\'(0) %s (차/eps %s) max W/kap^2 %s (kap %s)'%(a,rho,b,tag,mp.nstr(n,4),mp.nstr(eps,3),mp.nstr(b*eps,4),' | '.join(out),mp.nstr(w0,2),mp.nstr(d2,6),mp.nstr(-2+2*w,6),mp.nstr((d2+2-2*w)/eps,4),mp.nstr(mx[0],5),mx[1]),flush=True)
