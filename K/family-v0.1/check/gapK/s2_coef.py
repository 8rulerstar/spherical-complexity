"""s2: [틈 K1] 과 단계 A-D. (i) 식 Pi (계수 16개) 로 쓴 Mj_red 와 행렬로 만든 Mj_red 의 일치 (복소 kappa 포함),
(ii) Omega 위에서 |pi - pi_0| x R (계수별), (iii) |W_red - hg부분 - psi| x R, |W - W_red| 대 e^{-.22R}, (iv) 가장자리: Mj - Mj_red = -N/2 + vol 차 (Theta 없음),
(v) 실수 [-1/4,1/4] 에서 W - psi 의 1, 2계 미분 x R (직접 차분) 과 코시 한계."""
from klib import *
import random,sys
random.seed(1)
names=['K_W','e5/n','l_eta/c_h','q_sig','q_eta/ch^2','q_eta cs/(n ch^2)','q_eta cs^2/(n ch)^2','p/nu_eps',"Delta'",'a2c Ha0','a2c eps/ch','a2c eps cs/(n ch)','s','sig11','sig12','sig22']
cases=CASES if len(sys.argv)<2 else [(int(sys.argv[1]),sys.argv[2])]
for a,rho in cases:
    L=lim0(a,rho);w=L['w']
    for b,tg,wh in PTS:
        D=setup(a,rho,b,tg,wh,extra=60);eps,R,p,rh=D['eps'],D['R'],D['p'],D['rho'];Q=base(D);n=Q['n'];B=D['B'];sd=Q['sd'];th=Q['th']
        hgmax=(1+th)*(D['t']*b*sd/p)**2/2
        res=0;dpi=[0]*16;dW=0;dWr=0;dEx=0;edge=0;detH=10;hinv=0
        pts=omega_pts(5)
        for kap in pts:
            pv=pivec(D,Q,kap);p0=pivec0(a,rho,kap);K0,lin,H=quad(D,kap,True);k,nue,r,s=geo(D,kap);ch=(k/p)**a
            # (i) 무작위 점에서 Pi + hg 부분 = 행렬 Mj_red
            for _ in range(2):
                dY=mpf(random.uniform(-2,2));st=mpf(random.uniform(-2,2));hg=mpf(random.uniform(-1,1))
                sg=dY/n;eta=(st-Q['cs']*sg)/ch;z=matrix([D['y']+n*sqrt(B)*sg,Q['Ha0']+eps*eta,hg])
                v1=K0+(lin.T*z)[0]-(z.T*H*z)[0]/2;v2=Pi(pv,rh,dY,st)+(1+th)*(D['t']*b*sd/p)*hg-(1+th)*hg*hg/2
                res=max(res,abs(v1-v2)/(1+abs(v1)))
            for i in range(16):dpi[i]=max(dpi[i],abs(pv[i]-p0[i])*R)
            c2,H2,cc=cvPi(pv,rh);Wr=cv(K0,lin,H);dWr=max(dWr,abs(c2+hgmax-Wr));detH=min(detH,abs(H2[0,0]*H2[1,1]-H2[0,1]**2)*abs(nue**2)*L['va'])
            dW=max(dW,abs(Wr-hgmax-psi(w,kap))*R)
            Ke,le,He=quad(D,kap,False);We=cv(Ke,le,He);dEx=max(dEx,abs(We-Wr)/exp(-mpf('.22')*R))
            # (iv) Mj - Mj_red 를 P_ex, P_red, eps_v 로 직접 (Theta 항 없이)
            M=pair_mats(D,k);Pe=inverse(M['Pex']);Pr=inverse(M['Pred'])
            for _ in range(2):
                yp=D['y']*(1+mpf(random.uniform(-1,1)));Ha=Q['Ha0']*(1+mpf(random.uniform(-2,1)));hg=Q['hg0']+mpf(random.uniform(-1,1))
                z=matrix([yp,Ha,hg]);d=matrix([D['E'],yp,0,Ha,0]);dm=d-hg*M['ev']
                N=(dm.T*Pe*dm)[0]-(d.T*Pr*d)[0]
                lhs=(Ke+(le.T*z)[0]-(z.T*He*z)[0]/2)-(K0+(lin.T*z)[0]-(z.T*H*z)[0]/2);rhs=-N/2+volex(D,kap)-volred(D,kap)
                edge=max(edge,abs(lhs-rhs)/(abs(lhs)+mpf(10)**-300))
        # (v) 실수 축: W - psi 의 1, 2계 미분
        Wf=lambda kap:cv(*quad(D,kap,False));h=mpf(10)**-10;d1m=d2m=0
        for x in (-25,-15,-5,0,10,20,25):
            kap=mpf(x)/100;f0,fp,fm=Wf(kap),Wf(kap+h),Wf(kap-h);nu=1-2*kap
            d1m=max(d1m,abs((fp-fm)/(2*h)-(-1/nu+1+2*w*kap))*R);d2m=max(d2m,abs((fp+fm-2*f0)/h**2-(-2/nu**2+2*w))*R)
        print(a,rho,b,'n',mp.nstr(n,3),'R',mp.nstr(R,4),'eps',mp.nstr(eps,3),'| (i) Pi 대 행렬 잔차',mp.nstr(res,2),'cvPi 대 행렬 W_red',mp.nstr(dWr,2),'| (iii) max_Omega |W_red-hg-psi| R =',mp.nstr(dW,3),'(코시 한계: 1계 40x, 2계 3200x)',
              '|W-W_red|/e^{-.22R} =',mp.nstr(dEx,2),'min |det H| nu^2 v_a =',mp.nstr(detH,4),'| (iv) 잔차',mp.nstr(edge,2),"| (v) 실수 축 max |(W-psi)'| R =",mp.nstr(d1m,3),"|(W-psi)''| R =",mp.nstr(d2m,3))
        print('    (ii) max_Omega |pi_i - pi_0i| x R:',', '.join(nm+' '+mp.nstr(v,3) for nm,v in zip(names,dpi)),flush=True)
