"""v3: 정확한 모형의 곱셈꼴 축소 (보조정리 R', 식 (4.1)-(4.6)) 와 쌍대 상계 (보조정리 G, 식 (5.1)-(5.6)).
(i)  (4.1) Q = hg^2 + (d - hg eps_v)' P_ex^{-1} (d - hg eps_v);  d' P_red^{-1} d = 닫힌 꼴 Q_red;  (4.4) ||P_ex - P_red|| <= 25 rho b^3 (p^b + chi^2).
(ii) (4.6) Q >= (1 - vth)(hg^2 + Q_red),  vth = th1 + del' (고유한 크기 (4.3) 으로 잰다. 엉성한 한계 (4.5) 는 R 이 100 쯤 돼야 작다).
(iii)(5.3) 제약 (h' <= h, kappa rho' >= 0, mu >= 2 sqrt v) 아래 무작위 자료에서 T_ex - T <= Psi_ex + c_g^2/(2 vth') - (ch/2) dy^2 - C_H (h-h') - |C_r||rho'|.
(iv) Psi_ex - psi, 부호 조건."""
import random
from lib3 import *
random.seed(3)
def dual_ex(D,k,M,vth):
    a,b,rho,p,E,y,h,m,t,B,al,X=D['a'],D['b'],D['rho'],D['p'],D['E'],D['y'],D['h'],D['m'],D['t'],D['B'],D['al'],D['X']
    Ha0,Hg0,hg0,sd=ref_euler(D);vp=1-vth;s=(p-k*k)/p;S11=sig(a,al,s)[0];ch=(k/p)**a;cr=(k/p)**(a-1)*sqrt(s);cmu=k/(sqrt(p)*sqrt(p-k*k))
    g0=(y-a*E)/(b-a);Ly=m-vp*b*g0/(rho*(b-a));ga=-(b-a)*Ly;v10=E-g0-ch*Ha0
    LH=t*a/p-vp*Ha0/(al*p**a);CH=LH+ga*ch;Cr=-t*cmu+ga*cr;cg=t*b*sd/p-vp*hg0-CH*sd;chv=vp*b/(rho*(b-a)**2)-1/(2*B)
    vol=log((p-k*k)/(X(1,mpf(1))*X(1,p)-X(1,k)**2))/2
    Kex=1+Th(B,y)-y*y/(4*B)+Th(D['v'],D['la'])+vol-D['T']
    Psi=Kex+y*y/(4*B)-vp*g0*g0*b/(2*rho)-vp*hg0**2/2-vp*Ha0**2/(2*al*p**a)-ga*v10+ga*ga*S11/(2*vp)
    return dict(Psi=Psi,CH=CH,Cr=Cr,cg=cg,chv=chv,ga=ga)
for a,rho,b,n in((3,'.5',2560,.8),(3,'.5',40960,.6),(5,'.1',40960,.85),(4,'.6',2560,.61),(8,'.8',40960,.5)):
    D=setup(a,rho,b,n,'n',extra=80);L=lim0(a,rho);w=L['w'];eps,p,R=D['eps'],D['p'],D['R'];Ha0,Hg0,hg0,sd=ref_euler(D)
    print('a',a,'rho',rho,'b',b,'n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],4),'R',mp.nstr(R,4),'eps',mp.nstr(eps,3),'e^{-R/5}',mp.nstr(exp(-R/5),3))
    for kap in(mpf('-.25'),mpf('-.2'),mpf('.2'),mpf('.25')):
        k=p+kap*eps;M=pair_mats(D,k);r=M['r'];chi=M['chi']
        dn=norm(M['Pex']-M['Pred'],2) if False else max(abs(x) for x in (M['Pex']-M['Pred']))*5
        bound=25*D['rho']*b**3*(p**b+chi**2);lam=min(eigsy(M['Pred'],eigvals_only=True))
        Pi=inverse(M['Pred']);th1=sqrt((M['ev'].T*Pi*M['ev'])[0]);Lc=mp.cholesky(M['Pred']);Li=inverse(Lc);dl=max(abs(x) for x in eigsy(Li*(M['Pex']-M['Pred'])*Li.T,eigvals_only=True))
        vth=th1+dl;vthb=sqrt(3*D['rho']*b*chi**2/lam)+bound/lam
        # (i),(ii) 무작위 자료
        w1=0;w2=0;minratio=mpf(10)**9
        for i in range(40):
            sc=random.choice([1,1e2,1e6]);yp=D['y']*(1+random.gauss(0,.3));hp=D['h']+eps*random.gauss(0,3)*random.choice([1,1/float(eps)]);rp=sqrt(eps)*random.gauss(0,2)
            hg=hg0+random.gauss(0,1)*sc;zeta=(b-a)*sd*hg;lp=(a*hp+zeta)/sqrt(p);Ha=hp-zeta/(b-a)
            T,mu,Q=Tex(D,k,yp,hp,lp,rp,M);d5=matrix([D['E'],yp,0,Ha,rp]);dd=d5-hg*M['ev']
            Q2=hg**2+(dd.T*inverse(M['Pex'])*dd)[0];w1=max(w1,abs(Q-Q2)/abs(Q))
            Qr=(d5.T*inverse(M['Pred'])*d5)[0];Qc=parts(D,k,yp,Ha,rp)['Q'];w2=max(w2,abs(Qr-Qc)/abs(Qr))
            minratio=min(minratio,(Q/(hg**2+Qr)-1))
        print('  kap',mp.nstr(kap,3),'chi',mp.nstr(chi,3),'| (4.1) 잔차',mp.nstr(w1,2),'| Q_red 닫힌꼴 잔차',mp.nstr(w2,2),'| max|P_ex-P_red| x5 / 한계(4.4)',mp.nstr(dn/bound,2),'| lam_min(P_red)',mp.nstr(lam,3),'lam b/eps^2..=',mp.nstr(lam/min(1/mpf(b),eps**2),3),'| vth = th1 + del\'',mp.nstr(th1,3),'+',mp.nstr(dl,3),'(엉성한 한계 (4.5):',mp.nstr(vthb,3),') | min(Q/(hg^2+Q_red) - 1)',mp.nstr(minratio,3),'(>= -vth)',flush=True)
        if vth>=mpf('.5'):print('   (vth >= 1/2)');continue
        G=dual_ex(D,k,M,vth);sgn=1 if kap>0 else -1
        print('     Psi_ex',mp.nstr(G['Psi'],6),'psi',mp.nstr(psi(w,kap),6),'(Psi_ex-psi)/eps',mp.nstr((G['Psi']-psi(w,kap))/eps,5),'x R',mp.nstr((G['Psi']-psi(w,kap))*R,4),'| 축소 Psi_eps 와의 차',mp.nstr(G['Psi']-dual(D,k)[0],3),
              '| eps C_H',mp.nstr(G['CH']*eps,4),'sqrt(eps) C_r',mp.nstr(G['Cr']*sqrt(eps),4),'(예측',mp.nstr(-2*kap*L['t0']/sqrt(1-2*kap),4),') c_g^2/2',mp.nstr(G['cg']**2/2,3),'ch B',mp.nstr(G['chv']*D['B'],4))
        worst=-mpf(10)**9;cnt=0
        for i in range(250):
            sc=random.choice([1,10,1e3]);dy=sqrt(D['B'])*random.gauss(0,1)*random.choice([.1,1,10]);dh=-abs(random.gauss(0,1))*random.choice([float(eps),1,100]);rp=sgn*abs(random.gauss(0,1))*random.choice([float(sqrt(eps)),1,30])
            hp=D['h']+dh;hg=hg0+random.gauss(0,1)*random.choice([0,1,1e3,1e8]);zeta=(b-a)*sd*hg;lp=(a*hp+zeta)/sqrt(p)
            T,mu,Q=Tex(D,k,D['y']+dy,hp,lp,rp,M)
            if mu<2*sqrt(D['v']):continue
            cnt+=1;rhs=G['Psi']+G['cg']**2/(2*(1-vth))-G['chv']/2*dy**2-G['CH']*(-dh)-abs(G['Cr'])*abs(rp);worst=max(worst,T-D['T']-rhs)
        print('     (5.3) 무작위',cnt,'점: max(좌변 - 우변) =',mp.nstr(worst,4),'(<= 0 이어야)',flush=True)
