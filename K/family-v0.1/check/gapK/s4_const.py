"""s4: 명시 상수와 단계 C 의 크기. (i) Omega 위 기하 부등식 (K.md (2.1)-(2.5)), (ii) psi = CV(pi_0) 의 복소 항등식,
(iii) ||P_ex^-1 - P_red^-1|| eps^4/(b theta), N 의 계수 크기 / (b^5 theta^(1/2)), vol_ex - vol_red, (iv) K (a): W(0), W'(0), K_W(0) = QQ_ref(0)/2 + (지수적으로 작음)."""
from klib import *
nm=lambda M:max(abs(M[i,j]) for i in range(M.rows) for j in range(M.cols))
for a,rho in CASES:
    L=lim0(a,rho);w=L['w'];rh=mpf(rho)
    for b,tg,wh in PTS:
        D=setup(a,rho,b,tg,wh,extra=60);eps,R,p,al=D['eps'],D['R'],D['p'],D['al'];Q=base(D);th=exp(-mpf('.444')*R);e=[0]*9;mx=[0]*4;cvr=0
        KW0=pivec(D,Q,mpf(0))[0]
        for kap in omega_pts(6):
            k,nue,r,s=geo(D,kap);nu=1-2*kap;ch=(k/p)**a
            e[0]=max(e[0],abs(nue-nu)/(1.63*eps));e[1]=max(e[1],.43/abs(nue));e[2]=max(e[2],abs(p/nue-1/nu)/(.4*eps));e[3]=max(e[3],abs(s)/(1.6*eps))
            e[4]=max(e[4],abs(ch-1)/(.3*a*eps));e[5]=max(e[5],abs((ch-1)/eps-a*kap)/(a*a*eps));e[6]=max(e[6],abs((k*k/p)**b)/th,abs(k)**b/exp(-mpf('.722')*R))
            e[7]=max(e[7],abs(r)/(1.26*sqrt(eps)),abs(r/k)/(1.3*sqrt(eps)))
            e[8]=max(e[8],abs(pivec(D,Q,kap)[0]-KW0-log(nu)/2)/((.1+.6*a*(1-rh)/rh)*eps))
            cvr=max(cvr,abs(cvPi(pivec0(a,rho,kap),rh)[0]-psi(w,kap)))
            M=pair_mats(D,k);Pe=inverse(M['Pex']);Pr=inverse(M['Pred']);ev=M['ev']
            mx[0]=max(mx[0],nm(Pe-Pr)*eps**4/(b*th));c1=nm(Pe*ev);c2=abs((ev.T*Pe*ev)[0])
            mx[1]=max(mx[1],max(nm(Pe-Pr),c1,c2)/(mpf(b)**5*sqrt(th)));mx[2]=max(mx[2],abs(volex(D,kap)-volred(D,kap))/exp(-mpf('.72')*R));mx[3]=max(mx[3],nm(M['Pex']-M['Pred'])*nm(Pr))
        K0,l0,H0=quad(D,mpf(0));W0=cv(K0,l0,H0);zs=inverse(H0)*l0;h=mpf(10)**-10;W1=(cv(*quad(D,h))-cv(*quad(D,-h)))/(2*h)
        pv=pivec(D,Q,mpf(0));QQ0=-2*(Pi(pv,rh,mpf(0),mpf(0))-pv[0])
        print(a,rho,b,'n',mp.nstr(D['n'],3),'R',mp.nstr(R,4),'| (i) 좌변/우변 (모두 <= 1 이어야):',' '.join(mp.nstr(x,3) for x in e),'| (ii) |CV(pi_0)-psi|',mp.nstr(cvr,2),
              '| (iii) |Pex^-1-Pred^-1| eps^4/(b th)',mp.nstr(mx[0],3),'N 계수/(b^5 th^.5)',mp.nstr(mx[1],2),'vol차/e^-.72R',mp.nstr(mx[2],2),'|Del||Pred^-1|',mp.nstr(mx[3],2),
              "| (iv) W(0)",mp.nstr(W0,2),"W'(0)",mp.nstr(W1,2),'최대점-기준',mp.nstr(max(abs(zs[0]/D['y']-1),abs(zs[1]/Q['Ha0']-1),abs(zs[2]/Q['hg0']-1)),2),'K_W(0)-QQ_ref(0)/2',mp.nstr(KW0-QQ0/2,2),'(K_W(0)-w/4) R',mp.nstr((KW0-w/4)*R,3),flush=True)
