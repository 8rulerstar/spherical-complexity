"""(1) 보조정리 5.1 (복소 원판 |c| <= 1/2) 의 식별 수치 검증. M.md 1절의 식 번호 (D.k).
각 점에서 닫힌 원판의 격자 (반지름 .1, .25, .4, .5 x 각 24개 = 96점) 위의 최댓값을 낸다. "비" 는 (좌변)/(주장한 한계의 꼴) 이고 유계여야 한다.
마지막: 코시 적분으로 구한 L2''(c0) 와 실수 차분의 차 (해석성 확인), 그리고 (D.20) 의 코시 한계."""
import sys,time
from mlib import *
t0=time.time()
PTS=[(a,rho,b,tag) for a in(3,4,8) for b in(2560,163840) for rho,tag in(('.5','T0'),('.5','n.9'))]+[(3,'.2',163840,'n.6'),(8,'.8',163840,'n.99'),(4,'.5',10485760,'T0')]
if len(sys.argv)>1:PTS=[PTS[int(k)] for k in sys.argv[1:]]
def grid():
    return [mpf(r)*exp(mpc(0,2*pi*k/24)) for r in('.1','.25','.4','.5') for k in range(24)]
for a,rho,b,tag in PTS:
    D=point(a,rho,b,tag,extra=110)
    p,eps,R,n,w=D['p'],D['eps'],D['R'],D['n'],D['w'];rho_=D['rho'];N=n+1/n;va=(1-rho_)*(a-1);al=(1-rho_)/a;sp=sqrt(p)
    h,E,y,t=D['h'],D['E'],D['y'],D['t'];F=(b*E-y)/(b-a);gam=(y-a*E)/(b-a);Ap=(1-rho_)*p**(a-1);eta=rho_*p**(b-1)
    eR=exp(-R/2);M={}
    def rec(k,x):M[k]=max(M.get(k,mpf(0)),abs(x))
    # c 와 무관한 자료의 사실 (P2 (2.14), (2.15), (2.17), (0.10), (0.11))
    v0t=(F-h)/eps;d14=(v0t-t*va/2)/(eps+1/R);d15=(gam**2*b/rho_-N**2)*R
    q0=p;_,Q0,_,_,_,S0m,v0m=L2red(D,q0,parts=True);K1=S0m[0,0];d17=(Q0-(gam**2*b/rho_+(F-h)**2/K1))/eps
    for c in grid():
        q=p+eps*c;r=(1-c)*R;vl,Q0c,Qt,S,v,S0x,v0x=L2red(D,q,parts=True)
        sig2=(1-q)/(1+q);nu2=eps*(1+c)/(1+q)
        rec('(D.1) |sig|^2/(3eps/2)',sig2/(3*eps/2));rec('(D.1) |nu|^2/(3eps/2)',nu2/(3*eps/2));rec('(D.1) 1/|1+q|',1/(1+q))
        rec('(D.2) |q^b|/e^(-R/2+R eps/8)',q**b/exp(-R/2+R*eps/8));rec('(D.2) |e^-r|/e^(-R/2)',exp(-r)/eR)
        Ntc=Nt(r);rec('(D.3) |N_t-1|/((1+3R)e^(-R/2))',(Ntc-1)/((1+3*R)*eR));d=sqrt(Ntc)
        # a 차 블록 = S - Gam
        qb=q**b;s1=sqrt(1-q*q);G11=rho_*(1+qb)/b;G1t=rho_*q**(b-1)*s1;Gtt=rho_*(1-qb+(b-1)*q**(b-2)*(1-q*q));Gnn=rho_*(1+q**(b-1))
        A00=S[0,0];A0t=S[0,2];A0n=S[0,3];Att=S[2,2]-Gtt;Ann=S[3,3]-Gnn;Atn=S[2,3]
        rec('(D.5) Gam 블록 잔차',max(abs(S[1,1]-G11),abs(S[1,2]-G1t),abs(S[0,1]),abs(S[1,3]))*b)
        rec('(D.6) |A00/eps^2-(va/2)p^(a-2)(1+c^2)|/eps',(A00/eps**2-va/2*p**(a-2)*(1+c*c))/eps);rec('(D.6) eps^2/|A00| (<= 8/va=%s)'%nstr(8/va,3),eps**2/A00)
        rec('(D.7) |A0t|/eps^1.5',A0t/eps**mpf('1.5'));rec('(D.7) |A0n|/eps^1.5',A0n/eps**mpf('1.5'));rec('(D.7) |Att|/eps',Att/eps);rec('(D.7) |Ann|/eps',Ann/eps);rec('(D.7) |Atn|/eps^2',Atn/eps**2)
        rec('(D.8) |b Gam11-rho|/e^(-R/2)',(b*G11-rho_)/eR);rec('(D.8) sqrt(b)|Gam1t|/(sqrt(R) e^(-R/2))',sqrt(mpf(b))*G1t/(sqrt(R)*eR));rec('(D.8) |Gamtt-rho|/(R e^(-R/2))',(Gtt-rho_)/(R*eR));rec('(D.8) |Gamnn-rho|/e^(-R/2)',(Gnn-rho_)/eR)
        # 축척, 기준 행렬 S0' = diag(A00/eps^2, rho, rho, rho)
        dg=[eps,1/sqrt(mpf(b)),d,mpf(1)];St=matrix(4);vt=matrix(4,1)
        for i in range(4):
            vt[i]=v[i]/dg[i]
            for j in range(4):St[i,j]=S[i,j]/(dg[i]*dg[j])
        S0p=matrix(4);S0p[0,0]=A00/eps**2
        for i in(1,2,3):S0p[i,i]=rho_
        Ep=St-S0p;lamp=min(va/8,rho_)
        rec('(D.9) |E0t|/sqrt(eps)',Ep[0,2]/sqrt(eps));rec('(D.9) |E0n|/sqrt(eps)',Ep[0,3]/sqrt(eps))
        rest=max(abs(Ep[i,j]) for i,j in((0,0),(0,1),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)));rec('(D.9) 나머지 성분/(eps+R e^(-R/2))',rest/(eps+R*eR))
        rec("(D.10) ||E'||_F/sqrt(eps)",opn(Ep)/sqrt(eps));rec("(D.10) ||E'||_F/(lam'/2) (<=1 이면 보조정리 P 의 가정)",opn(Ep)/(lamp/2));rec("(D.10) 2 ||S0'^-1|| ||E'||_F (실제 값. <=1 이면 충분)",2*max(abs(eps**2/A00),1/rho_)*opn(Ep));rec("(D.10) ||S~^-1||_F (가역성)",opn(inverse(St)))
        rec('(D.11) |v~_t|/sqrt(eps)',vt[2]/sqrt(eps));rec('(D.11) |v~_n|/sqrt(eps)',vt[3]/sqrt(eps));rec('(D.11) |v~_1|/(2N)',vt[1]/(2*N))
        Qmain=(F-h)**2/A00+gam**2*b/rho_;rec('(D.13) |Qt-주요항|/(eps+N^2 R e^(-R/2))',(Qt-Qmain)/(eps+N*N*R*eR))
        Ap_=Ap;xq=(1-rho_)*q**(a-1)+rho_*q**(b-1);kap=(xq-Ap_)/(1-Ap_);rec('(D.14) |kap|/(eps+e^(-R/2))',kap/(eps+eR));rec('(D.14) |log(1-kap^2)|/(eps^2+e^-R)',log(1-kap*kap)/(eps**2+eR**2))
        Kc=A00-K1;brk=(F-h)**2*Kc/(K1*(K1+Kc));rec('(D.15) |(F-h)^2[1/K1-1/A00]-(w/2)c^2/(1+c^2)|*R',(brk-w/2*c*c/(1+c*c))*R)
        lr=vl+Q0c-Qt;rec('(D.16) R|L2red-B_0|',R*(lr-Bfun(c,w)))
        # 정확한 모형
        dd=delta_formulas(D,c);Dl=matrix(4);dvt=matrix(4,1)
        for i in range(4):
            dvt[i]=dd['dv'][i]/dg[i]
            for j in range(4):Dl[i,j]=dd['Dp'][i,j]/(dg[i]*dg[j])
        bpb=b*p**b;rec('(D.17) ||Dl~||_F/(b p^b)',opn(Dl)/bpb);rec('(D.17) |dv~|/(b p^b)',opn(dvt)/bpb)
        alt=[dd['al'][i]/dg[i] for i in range(4)];bet=[dd['be'][i]/dg[i] for i in range(4)];b0t=[dd['b0'][i]/dg[i] for i in range(4)]
        nrm=lambda u:sqrt(sum(abs(x)**2 for x in u))
        rec('(D.17) |al~|sqrt(eps)',nrm(alt)*sqrt(eps));rec('(D.17) |be~|/(eta R)',nrm(bet)/(eta*R));rec('(D.17) |be0~|^2/(R p^b)',nrm(b0t)**2/(R*p**b))
        ap=Ap+eta;kex=(xq-ap)/(1-ap);rec('(D.18) |log(1-kex^2)-log(1-kap^2)|/p^b',(log(1-kex*kex)-log(1-kap*kap))/p**b)
        lx=L2closed(D,c,'ex');rec('(D.19) |L2-L2red|/(b(1+N^2)p^b)',(lx-lr)/(bpb*(1+N*N)));rec('(D.20) R|L2-B_0|',R*(lx-Bfun(c,w)))
    # 코시: L2''(c0) (반지름 1/4, 48점 사다리꼴) 대 실수 차분
    f=lambda c:L2closed(D,c,'ex');hfun=lambda c:f(c)-Bfun(c,w);cau=[]
    for c0 in('-.25','0','.25'):
        c0=mpf(c0);rad=mpf(1)/4;K_=48;zs=[exp(mpc(0,2*pi*k/K_)) for k in range(K_)];vals=[hfun(c0+rad*z) for z in zs]
        d2c=2/rad**2*sum(vv/z**2 for vv,z in zip(vals,zs))/K_;st=mpf(10)**-12;d2r=(hfun(c0+st)-2*hfun(c0)+hfun(c0-st))/st**2
        sup=max(abs(vv) for vv in vals)
        cau.append('c0 %s: h\'\'(코시) %s h\'\'(차분) %s 차 %s, 32 sup|h| %s (>= |h\'\'|), R h\'\' %s'%(nstr(c0,2),nstr(d2c.real,8),nstr(d2r,8),nstr(abs(d2c-d2r),2),nstr(32*sup,4),nstr(R*d2r,4)))
    print('### a %d rho %s b %d %s dps %d: R %s eps %s n %s N^2 %s w %s T %s | b^3 e^(-R/2) R = %s (가정 (S): <= 1)'%(a,rho,b,tag,mp.dps,nstr(R,5),nstr(eps,3),nstr(n,4),nstr(N*N,4),nstr(w,5),nstr(D['T'],3),nstr(mpf(b)**3*eR*R,2)))
    print("  자료: (2.14) ((F-h)/eps - t va/2)/(eps+1/R) = %s, (2.15) R(gam^2 b/rho - N^2) = %s, (2.17) (Q0-주요항)/eps = %s, (0.10) eps N^2 R = %s, (0.11) eps R = %s, lam' = %s"%(nstr(d14,3),nstr(d15,3),nstr(d17,3),nstr(eps*N*N*R,3),nstr(eps*R,3),nstr(min(va/8,rho_),3)))
    for k in M:print('  %-55s %s'%(k,nstr(M[k],3)))
    for s in cau:print('  (D.21) '+s)
    print('  %.0fs'%(time.time()-t0),flush=True)
