"""3절 검증 (극한 부등식 E2'). 자료 없이 G 만 쓴다.
(a) 항등식 (3.5): G = lam - T_lim + beta.  (b) D <= 1/4, D <= e^{-r}, 2r/(1-e^{-2r}) <= 1+2r ((3.6)).
(c) (L): lam <= (1/2) log(1+2r) - om(n), (Bk): G <= -(1-w) c^2/2 - (1/2) log(1-e^{-2r}) + N^2 e^{-r}  ((3.7), (3.8)).
(d) T_lim >= -C_T/R 이면 1/n^2 <= 2 log R ((3.9)).
(e) sup_{1/4 <= |c| < 1} G 를 n, w, C_T 격자에서: R 은 T_lim(n,R,w) = -C_T/R 인 가장 작은 R (가장 나쁜 경우) 과 max(그것, R_min) (R_min = 30, 100).
    비교값: -om(n)/2 (층), -(1-w)/64 (덩어리)."""
from p2lib import *
from mpmath import findroot,lambertw
mp.dps=80
def lam(r,n):
    N=n+1/n;A=Nt(r)/Db(r);return mpf(1)/2+log(2*r/(1-exp(-2*r)))/2-N*N*(A-mpf(1)/2)+n*n/2-log(n)
def beta(c,w):return log((1+c)/2)/2+w/2*(c*c/(1+c*c)-mpf(1)/2)
def Rworst(n,w,CT):
    """T_lim(n,R,w) = -CT/R 의 가장 큰 근 아래쪽 경계: T_lim + CT/R 는 R >= 2 CT 에서 증가. 이분법."""
    f=lambda R:Tlim(n,R,w)+CT/R
    lo=mpf(2*CT) if CT>0 else mpf(10)**-30;hi=mpf(10)
    if f(lo)>=0:return lo
    while f(hi)<0:hi*=10
    for _ in range(300):
        mid=(lo+hi)/2
        if f(mid)<0:lo=mid
        else:hi=mid
    return hi
# (a)-(c)
w1=mpf(0);w2=mpf(-9);w3=mpf(-9);w4=mpf(-9)
rs=[mpf(10)**(mpf(j)/8) for j in range(-48,40)]
for w in('.05','.3','.6','.9'):
    w=mpf(w)
    for n in('.05','.2','.5','.8','.95','.999'):
        n=mpf(n);N=n+1/n
        for R in(mpf(20),mpf(10)**4,mpf(10)**40):
            for r in rs:
                c=1-r/R
                if not -1<c<1:continue
                g=Gfun(c,w,R,n);w1=max(w1,abs(g-(lam(r,n)-Tlim(n,R,w)+beta(c,w)))/(1+abs(g)))
                w3=max(w3,lam(r,n)-(log(1+2*r)/2-om(n)));w4=max(w4,g-(-(1-w)*c*c/2-log(1-exp(-2*r))/2+N*N*exp(-r)))
for r in rs:w2=max(w2,Dfun(r)-mpf(1)/4,Dfun(r)-exp(-r),2*r/(1-exp(-2*r))-(1+2*r))
print('(a) 항등식 (3.5) 최대 상대 잔차',nstr(w1,3));print('(b) max(D-1/4, D-e^-r, 2r/(1-e^-2r)-(1+2r)) =',nstr(w2,3),'(<= 0 이어야)')
print('(c) max(lam-상계 (L)) =',nstr(w3,3),', max(G-상계 (Bk)) =',nstr(w4,3),'(둘 다 <= 0 이어야)')
# (d), (e)
def supG(n,w,R):
    best=(mpf(-99),0)
    cs=[mpf(j)/400 for j in range(100,400)]+[-mpf(j)/400 for j in range(100,400)]+[1-mpf(10)**(mpf(j)/10)/R for j in range(-80,200)]
    for c in cs:
        if not(mpf(1)/4<=abs(c)<1):continue
        g=Gfun(c,w,R,n)
        if g>best[0]:best=(g,c)
    return best
print('(d),(e): w n C_T | R_worst, (1/n^2)/(2 log R) | R_min: sup G (위치 c, r) ... | -om(n)/2, -(1-w)/64')
bad=0
for w in('.05','.3','.586','.71','.9'):
    w=mpf(w)
    for n in('.05','.1','.2','.3','.4','.5','.6','.7','.8','.9','.95'):
        n=mpf(n)
        for CT in(0,3):
            Rw=Rworst(n,w,CT);rat=(1/n**2)/(2*log(Rw));out=[]
            for Rmin in(0,30,100):
                R=max(Rw,mpf(Rmin));g,c=supG(n,w,R);out.append('%s (c %s, r %s)'%(nstr(g,4),nstr(c,4),nstr((1-c)*R,3)))
                if Rmin==100 and g>=0:bad+=1
            print('w %s n %s C_T %d | R_worst %s, 비 %s | %s | %s, %s'%(nstr(w,3),nstr(n,3),CT,nstr(Rw,4),nstr(rat,3),' ; '.join(out),nstr(-om(n)/2,3),nstr(-(1-w)/64,3)))
print('R >= max(R_worst, 100) 에서 sup G >= 0 인 경우 수:',bad)
# (f) 복소 원판 |c| <= 1/2 에서 |mu_b| <= 2 e^{-R} + 4 N^2 e^{-R/2}  ((3.12))
wf=mpf(0)
for R in(mpf(8),mpf(20),mpf(100)):
    for n in('.2','.6','.95'):
        n=mpf(n);N=n+1/n
        for k in range(64):
            c=mpc(0,2*pi*k/64);c=exp(c)/2;r=(1-c)*R;mu=-log(1-exp(-2*r))/2+N*N*Dfun(r);wf=max(wf,abs(mu)/(2*exp(-R)+4*N*N*exp(-R/2)))
print('(f) |c| = 1/2 위 |mu_b| / (2 e^-R + 4 N^2 e^-R/2) 의 최대:',nstr(wf,3),'(<= 1 이어야)')
