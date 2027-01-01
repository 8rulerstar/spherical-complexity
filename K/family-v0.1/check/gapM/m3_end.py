"""(3) c -> 1 끝의 개선된 논법 (M.md 3절, 보조정리 3.2') 의 수치 검증.
(가) 상수: w_a, wbar, kp, 새 논법의 n_1, N_1^2, sigma, R_B 와 P2 보조정리 3.2 의 n_1, r_2, R_1 (같은 wbar, C_T = 3).
(나) 부등식 (E.1)-(E.5) 의 격자 검증, (다) 보조정리 3.2' 의 결론 (|c| >= 1/4 에서 G <= -kp) 을 R = R_1' 이상에서 훑기, 실제 문턱 (sup G = 0 이 되는 R) 과 비교.
(라) 정확한 L2 로: 층 r < r_0 에서 L2 <= -(om+T) + sigma, R(L2-G), R|L2-G^| (G^ = G + T_lim - T), 끝값 L2(1-) + om + T."""
import sys,time
from mlib import *
mp.dps=30;t0=time.time()
def D_(r):return Dfun(r)
def r0f(n,kp):N=n+1/n;return log((N*N+1)/kp)
s1=log(1+2*log(mpf(4)))/2
def sigf(n,kp):r0=r0f(n,kp);return max(s1,log(1+2*r0)/2-1+4*exp(-r0))
def chi(r):return log(1+2*r)/2-1+4*min(mpf(1)/4,exp(-r))
def bis(f,lo,hi,it=80):
    # f(lo) True, f(hi) False 인 경계
    for _ in range(it):
        mid=(lo+hi)/2
        if f(mid):lo=mid
        else:hi=mid
    return lo
print('s_1 = (1/2) log(1 + 2 log 4) =',nstr(s1,8))
print('(가) 상수 (C_T = 3)')
CT=mpf(3);CONST={}
for a in(3,4,5,8,20):
    w_a=wa(a);wbar=(1+w_a)/2;kp=(1-wbar)/64
    ok=lambda n:om(n)>=sigf(n,kp)+2*kp
    # om - sigma 는 (0,1] 에서 감소 (om 감소, sigma 는 n 이 작을수록 큼: 격자로 단조성 확인)
    gr=[mpf(k)/1000 for k in range(20,1001)];vals=[om(n)-sigf(n,kp) for n in gr];mono=all(vals[i]>=vals[i+1] for i in range(len(vals)-1))
    n1=bis(ok,mpf('.02'),mpf(1));N1=n1+1/n1;RB=exp(wbar/2+N1*N1/2+2*sigf(n1,kp)+2*kp);R1n=max(CT/kp,RB)
    # P2 보조정리 3.2: n_1 (모든 n <= n_1 에서 -(1/2)log(1-e^{-2 r_1}) + (4/n^2) e^{-r_1} <= kp), r_2, R_1 (delta 무관 부분)
    r1=lambda n:(exp(om(n))-1)/2;f2=lambda n:-log(1-exp(-2*r1(n)))/2+4/n**2*exp(-r1(n))<=kp
    n1o=bis(f2,mpf('.02'),mpf(1));N1o=n1o+1/n1o;r2=bis(lambda r:-log(1-exp(-2*r))/2+N1o**2*exp(-r)>kp,mpf(1),mpf(200));R1o=(2*r2+1)*exp(mpf(5)/2+N1o**2/2)
    CONST[a]=(w_a,wbar,kp,n1,R1n)
    print('a %d: w_a %s wbar %s kp %s | 새: n_1 %s N_1^2 %s sigma(n_1) %s R_B %s R_1\' = max(C_T/kp, R_B) = %s (om-sigma 단조: %s) | P2: n_1 %s N_1^2 %s r_2 %s R_1 >= %s, c_0(delta=.1) %s c_0(.05) %s (새 c_0 = kp)'%(
        a,nstr(w_a,6),nstr(wbar,5),nstr(kp,4),nstr(n1,5),nstr(N1*N1,5),nstr(sigf(n1,kp),5),nstr(RB,5),nstr(R1n,5),mono,nstr(n1o,5),nstr(N1o**2,5),nstr(r2,5),nstr(R1o,4),nstr(min(kp,om(mpf('.9'))/4),3),nstr(min(kp,om(mpf('.95'))/4),3)))
print('(나) 부등식')
rs=[mpf(10)**(mpf(k)/20-6) for k in range(0,170)]   # r: 1e-6 ... 300
m1=max(D_(r)/min(mpf(1)/4,exp(-r)) for r in rs);print('(E.1) max D(r)/min(1/4, e^-r) =',nstr(m1,8),'(<= 1)')
m2=max((2*r/(1-exp(-2*r)))/(1+2*r) for r in rs);print('(E.2) max [2r/(1-e^{-2r})]/(1+2r) =',nstr(m2,8),'(<= 1)')
m3=max((-log(1-exp(-2*r))/2+NN*exp(-r))/(exp(-r)*(1+NN)) for r in rs if r>=mpf('.35') for NN in(4,10,100,10**4));print('(E.3) max [-(1/2)log(1-e^{-2r}) + N^2 e^{-r}]/(e^{-r}(1+N^2)), r >= .35:',nstr(m3,6),'(<= 1)')
m4=mpf(-10)
for NN in(mpf(4),mpf('4.5'),mpf(6),mpf(10),mpf(50),mpf(1000)):
    for r in rs:
        phi=log(2*r/(1-exp(-2*r)))/2+NN*D_(r);m4=max(m4,phi-NN/4-chi(r))
print('(E.4) max [phi_N(r) - N^2/4 - chi(r)] =',nstr(m4,6),'(<= 0)')
m5=mpf(-10)
for r0 in(mpf(2),mpf(6),mpf(9),mpf(14),mpf(30),mpf(100)):
    sg=max(s1,log(1+2*r0)/2-1+4*exp(-r0));m5=max(m5,max(chi(r)-sg for r in rs if r<=r0))
print('(E.4\') max_{r <= r_0} chi(r) - max(s_1, chi(r_0)):',nstr(m5,6),'(<= 0)')
# (E.5): r < r_0(n) 이면 G(c) <= -(om + T_lim) + sigma(n). 그리고 항등식 om + T_lim = (1/2) log R - w/4 - N^2/4
m6=mpf(-10);m7=mpf(0);cnt=0
for w in(mpf('.05'),mpf('.4'),mpf('.71'),mpf('.9')):
    kp=(1-w)/64
    for n in[mpf(k)/20 for k in range(1,21)]:
        N=n+1/n;r0=r0f(n,kp);sg=sigf(n,kp)
        for R in(mpf(5),mpf(30),mpf(300),mpf(10)**4,mpf(10)**7):
            m7=max(m7,abs(om(n)+Tlim(n,R,w)-(log(R)/2-w/4-N*N/4)))
            for r in rs:
                if r>=r0 or r>=2*R:continue
                c=1-r/R;cnt+=1;m6=max(m6,Gfun(c,w,R,n)+om(n)+Tlim(n,R,w)-sg)
print('(E.5) max [G(c) + om + T_lim - sigma(n)] over r < r_0(n): %s (<= 0, %d점), 항등식 잔차 %s'%(nstr(m6,6),cnt,nstr(m7,2)))
print('(다) 보조정리 3.2\' 의 결론과 실제 문턱')
cs=[mpf(1)/4+mpf(k)/400*mpf(3)/4 for k in range(0,400)]
def supG(w,R,n,neg=True):
    pts=[1-r/R for r in rs if r/R<mpf(3)/4]+cs+([-c for c in cs] if neg else [])
    return max(Gfun(c,w,R,n) for c in pts)
for a in(3,4,8):
    w_a,wbar,kp,n1,R1n=CONST[a];worst=mpf(-10);cnt=0;thr=mpf(0);thrn=None
    for w in(mpf('.05'),w_a/2,w_a,wbar):
        for n in[mpf(k)/40 for k in range(2,41)]:
            for mult in(1,2,10,1000,10**6):
                R=R1n*mult
                if Tlim(n,R,w)<-CT/R:continue
                cnt+=1;worst=max(worst,supG(w,R,n)+kp)
            if w==wbar and n>=mpf(".25"):
                # 실제 문턱: T_lim >= 0 인 R 가운데 sup_{c>=1/4} G >= 0 인 가장 큰 R (이분법, R_0(n) 부터)
                R0=n*n*exp(1+w/2+1/n**2)
                if supG(w,R0,n,False)>=0:
                    hi=R0
                    while supG(w,hi,n,False)>=0 and hi<mpf(10)**12:hi*=2
                    Rt=bis(lambda R:supG(w,R,n,False)>=0,hi/2,hi,40)
                    if Rt>thr:thr,thrn=Rt,n
    print('a %d: R = R_1\' x (1,2,10,1e3,1e6), T_lim >= -3/R 인 %d 조합에서 max [sup_{|c|>=1/4} G + kp] = %s (<= 0) | w = wbar 일 때 실제 문턱 (T_lim >= 0, sup_{c>=1/4} G >= 0 인 가장 큰 R): %s (n = %s), 증명의 R_1\' = %s'%(a,cnt,nstr(worst,5),nstr(thr,5),nstr(thrn,3) if thrn else '-',nstr(R1n,5)))
print('(라) 정확한 L2 (닫힌 꼴 (1.9))')
PTS=[(3,'.5',2560,'T0'),(3,'.5',163840,'T0'),(3,'.5',163840,'n.9'),(3,'.5',163840,'n.99'),(4,'.5',163840,'T0'),(4,'.5',163840,'n.9'),(8,'.5',163840,'T0'),(8,'.5',163840,'n.9'),(3,'.5',10485760,'T0'),(3,'.5',10485760,'n.99')]
for a,rho,b,tag in PTS:
    D=point(a,rho,b,tag,extra=100);R,n,w,T,eps=D['R'],D['n'],D['w'],D['T'],D['eps'];N=n+1/n;kp=(1-(1+wa(a))/2)/64;r0=r0f(n,kp);sg=sigf(n,kp);Tl=Tlim(n,R,w)
    rr=[mpf(10)**(mpf(k)/4-8) for k in range(0,45)];rr=[r for r in rr if r<R*mpf(3)/4];m_lay=mpf(-10);m_one=mpf(-10);m_two=mpf(0);m_hat=mpf(0);mx=mpf(-10)
    for r in rr+[(1-c)*R for c in(mpf('.25'),mpf('.3'),mpf('.5'),mpf('.7'),mpf('.9'))]:
        c=1-r/R;l=L2closed(D,c,'ex');g=Gfun(c,w,R,n);mx=max(mx,l)
        if r<r0:m_lay=max(m_lay,l+om(n)+T-sg)
        m_one=max(m_one,R*(l-g));m_two=max(m_two,R*abs(l-g));m_hat=max(m_hat,R*abs(l-(g+Tl-T)))
    lend=L2closed(D,1-mpf(10)**-12/R,'ex');e_end=lend+om(n)+T
    print('a %d rho %s b %d %s: R %s n %s T %s om %s | 끝값 L2(1-) %s, -(om+T) %s, 차 %s (x R: %s, /eps: %s) | max_{r<r_0} [L2 + om + T - sigma] %s (<= 0), r_0 %s sigma %s | c>=1/4: max L2 %s, R max(L2-G) %s, R max|L2-G| %s, R max|L2-G^| %s, R(T-T_lim) %s | %.0fs'%(
        a,rho,b,tag,nstr(R,5),nstr(n,4),nstr(T,4),nstr(om(n),4),nstr(lend,6),nstr(-(om(n)+T),6),nstr(e_end,3),nstr(R*e_end,3),nstr(e_end/eps,3),nstr(m_lay,4),nstr(r0,4),nstr(sg,4),nstr(mx,4),nstr(m_one,3),nstr(m_two,3),nstr(m_hat,3),nstr(R*(T-Tl),3),time.time()-t0),flush=True)
