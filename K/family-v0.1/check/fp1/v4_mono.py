"""3절: 미분 공식 (3.1)-(3.6) 과 단조성. 미분은 mpmath 의 수치 미분 (정밀도 60자리).
(가) 영역 D_b = {3 log b <= R, eps <= eps_0} 의 점들: eps dlog n/deps, eps dT/deps 대 1/n^2 - 1/2, t0 dE/deps 대 1/2 - 1/n^2, dT/deps + beta dE/deps (르장드르).
(나) 전 구간 (0, eps_max] 격자에서 n, T, E 의 단조성이 깨지는 곳."""
from lib import *
mp.dps=60
def f(a,rho,b,key):
    return lambda e:getattr(Q(a,rho,b,e),key)
print('(가) 열: a rho b R n | eps n\'/n | (3.1) 잔차 | eps T\' , 1/n^2-1/2 , 비 | t0 E\' , 1/2-1/n^2 , 비 | (T\'+beta E\')/|T\'| | 오차/(eps+1/R+b e^-R)(1+1/n^2 의 상대)')
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8')):
    for b in (10**4,10**7,10**12):
        Rs=[3*log(mpf(b)),mpf(b)**mpf('.4'),sqrt(mpf(b))/4,sqrt(mpf(b))/2]
        for R in Rs:
            eps=R/b;q=Q(a,rho,b,eps)
            dn=mp.diff(f(a,rho,b,'n'),eps);dT=mp.diff(f(a,rho,b,'T'),eps);dE=mp.diff(f(a,rho,b,'E'),eps);dt=mp.diff(f(a,rho,b,'t'),eps)
            r31=dn/q.n-(1/eps-q.v/(1-q.ap)-dt/q.t)
            s=1/q.n**2;A=eps*dT;Bm=s-mpf(1)/2;Cc=q.t0*dE;Dd=mpf(1)/2-s
            errT=(A-Bm)/((eps+1/R+b*exp(-R))*(1+s));errE=(Cc-Dd)/((eps+1/R+b*exp(-R))*(1+s))
            print(a,rho,'1e%d'%round(float(mp.log10(b))),N(R,4),N(q.n,4),'|',N(eps*dn/q.n,6),'|',N(r31*eps,2),'|',N(A,5),N(Bm,5),N(A/Bm,6),'|',N(Cc,5),N(Dd,5),N(Cc/Dd,6),'|',N((dT+q.be*dE)/abs(dT),2),'|',N(errT,3),N(errE,3),flush=True)
print()
print('(나) 전 구간: eps 로그 격자 600점 (R = 1e-3 부터 eps = .45 까지). n 이 감소하는 구간들 (R 범위), 집합 S = {n <= .95, T >= 0} 의 연결 성분 (eps 범위)')
mp.dps=40
for a,rho,b in ((3,'.5',2560),(3,'.5',10**6),(4,'.6',40960),(5,'.2',2560),(5,'.2',10**6),(8,'.8',10**5),(20,'.95',640),(20,'.95',10**6),(3,'.05',640),(3,'.05',10**6),(3,'.95',10**4),(50,'.5',10**5)):
    lo=log(mpf('1e-3')/b,10);hi=log(mpf('.45'),10);es=[mpf(10)**(lo+(hi-lo)*j/600) for j in range(601)]
    qs=[Q(a,rho,b,e) for e in es]
    dec=[];cur=None
    for i in range(1,len(qs)):
        if qs[i].n<qs[i-1].n:
            if cur is None:cur=[i-1,i]
            else:cur[1]=i
        elif cur is not None:dec.append(cur);cur=None
    if cur is not None:dec.append(cur)
    comp=[];cur=None
    for i in range(len(qs)):
        if qs[i].n<=mpf('.95') and qs[i].T>=0:
            if cur is None:cur=[i,i]
            else:cur[1]=i
        elif cur is not None:comp.append(cur);cur=None
    if cur is not None:comp.append(cur)
    print(a,rho,b,'| n 감소 구간 (R):',[(N(qs[i].R,3),N(qs[j].R,3)) for i,j in dec],'| S 성분 (eps, R, n):',[((N(es[i],3),N(es[j],3)),(N(qs[i].R,3),N(qs[j].R,3)),(N(qs[i].n,3),N(qs[j].n,3))) for i,j in comp],flush=True)
