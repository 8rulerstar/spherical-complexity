"""s4: U0 의 접점 논법 (DC.md 4절), 정확한 모형 (6x6 공분산) 으로.
Lam(k; y',h',l') = T(E,y',k,h',l',0) + theta c(h', l'/sqrt p),  theta = (beta - b0)/b0.
W(kappa) = sup_{y',h',l' 제약 없음} [ Lam 의 접선 이차 상계 ] - T  (닫힌 꼴: 이차식의 최대).
확인: W(0) = 0, 최대점 = 기준 자료, W'(0) = 0, W'' -> psi'' = -2/(1-2 kappa)^2 + 2 w, W(kappa) <= 0."""
from dc_lib import *
import red
def Wfun(D):
    a,p,E,y,h,B,v,X,t,m=D['a'],D['p'],D['E'],D['y'],D['h'],D['B'],D['v'],D['X'],D['t'],D['m'];la=D['la'];l=sqrt(p)*la
    th=(D['be']-D['b0'])/D['b0'];ap=X(1,p)
    Nq=inverse(matrix([[X(0,p),p*ap],[p*ap,p*ap+p*p*v]]));J=matrix([[0,1,0],[0,0,sqrt(p)]]);NQ=J.T*Nq*J
    Jy=Th(B,y)-y*y/(4*B);dJ=m-y/(2*B)
    C0=1+Jy-dJ*y+(1+th)*(Th(v,la)-t*la)+th*(mpf(1)/2+log(p/ap)/2)-D['T'];l0=matrix([dJ,0,(1+th)*t/sqrt(p)])
    def W(kap,full=False):
        k=p+kap*D['eps'];r=sqrt(p-k*k);z=(k,r);pts=[(mpf(1),mpf(0)),z];Lx=[(q,i) for q in pts for i in(-1,0,1)]
        Si=inverse(matrix([[red.cov(X,q,i,ww,j) for ww,j in Lx] for q,i in Lx]));zh=(k/sqrt(p),r/sqrt(p))
        Dm=matrix([[0,0,0],[1,0,0],[0,0,0],[0,1,0],[0,0,zh[0]],[0,0,zh[1]]]);e0=matrix([E,0,0,0,0,0])
        H=Dm.T*Si*Dm+th*NQ;H[0,0]-=1/(2*B);bb=l0-Dm.T*Si*e0;zs=inverse(H)*bb
        val=C0+log((p-k*k)/(X(1,mpf(1))*ap-X(1,k)**2))/2-(e0.T*Si*e0)[0]/2+(bb.T*zs)[0]/2
        return (val,zs,H) if full else val
    return W,matrix([y,h,l])
for a,rho,x in((4,'.6','.45'),(3,'.3','.35'),(8,'.8','.4')):
    L=lim(a,rho,x);w=L['w'];print('a',a,'rho',rho,'x',x,'w',mp.nstr(w,6),'psi\'\'(0) =',mp.nstr(-2+2*w,6))
    for b in(2560,40960,655360):
        D=setup(a,rho,x,b,extra=60);W,ref=Wfun(D);eps=D['eps'];v0,zs,H=W(mpf(0),True)
        dd=mpf(10)**-8;d1=(W(dd)-W(-dd))/(2*dd);d2=(W(dd)-2*v0+W(-dd))/dd**2
        print(' b',b,'eps',mp.nstr(eps,3),'theta*eps',mp.nstr((D['be']-D['b0'])/D['b0']*eps,4),'| W(0)',mp.nstr(v0,3),'최대점-기준 (상대)',mp.nstr(max(abs(zs[i]-ref[i])/abs(ref[i]) for i in range(3)),3),"W'(0)",mp.nstr(d1,3),"W''(0)",mp.nstr(d2,8),"(W''(0)-psi''(0))/eps",mp.nstr((d2+2-2*w)/eps,4))
        out=[]
        for kap in('-.25','-.2','-.1','-.03','-.003','.003','.03','.1','.2','.25'):
            kp=mpf(kap);val=W(kp);out.append('%s: %s (psi %s, W/kap^2 %s)'%(kap,mp.nstr(val,5),mp.nstr(psi(w,kp),5),mp.nstr(val/kp**2,5)))
        print('   W(kappa): '+'; '.join(out),flush=True)
