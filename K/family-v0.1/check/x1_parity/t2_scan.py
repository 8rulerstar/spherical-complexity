"""t2: (C1) 을 a 짝수, b 홀수에서 q in (-p,0) 전체로 훑는다. 인자: a b [rho ...]
각 (rho, n) 에서: (i) x = -q/p 고른 격자 400점, (ii) sg = 1-x^2 의 로그 격자 (0.2 부터 p^(b-a) 1e-4 까지, 십진 자리마다 12점),
(iii) 띠 tt = sg/p^(b-a) in [tt_*/30, 30 tt_*] 로그 격자 240점과 황금 분할.
출력: 양수 점의 수, x<=1/2 에서 max L1/q^2, x>=1/2 에서 max L1 과 그 위치 (tt, q+p, b(q+p)), max L1 b^2, 극한 예측 sup G b^2."""
import sys,time
from x1lib import *
a=int(sys.argv[1]);b=int(sys.argv[2]);rhos=sys.argv[3:] or ['.2','.5','.8'];t0=time.time()
print('a b rho | n T R p^(b-a) | #양수 | max_{x<=1/2} L1/q^2 | max_{x>=1/2} L1 | tt_max (예측 tt_*) | q+p | b(q+p) | maxL1*b^2 | supG*b^2 | -(1-Vt^2)(p b0/t)^2/4')
for rho in rhos:
    pts=[('T=0',eps_T0(a,rho,b))]+[('n=%s'%s,eps_of_n(a,rho,b,mpf(s))) for s in ('.8','.95','.999')]
    eT=pts[0][1]
    for name,eps in pts:
        if eps is None or eT is None or eps<eT:print(a,b,rho,name,': T>0, n<1 구간 밖 (건너뜀)');continue
        D=setup(a,rho,b,eps);p=D['p'];pba=D['pba'];npos=0;m1=-mp.inf;m2=(-mp.inf,None)
        for i in range(1,400):
            x=mpf(i)/400;v=L1(D,1-x*x)
            if v>0:npos+=1
            if x<=mpf(1)/2:m1=max(m1,v/(p*x)**2)
            elif v>m2[0]:m2=(v,1-x*x)
        ls=log(mpf('.2'));le=log(pba*mpf('1e-4'));nst=int(12*float((ls-le)/log(10)))
        for i in range(nst+1):
            sg=exp(ls+(le-ls)*i/nst);v=L1(D,sg)
            if v>0:npos+=1
            if v>m2[0]:m2=(v,sg)
        ts=4*D['rho']*D['t']**2*p**(a-2)/(1-D['V']*D['t']**2)
        for i in range(241):
            sg=ts*pba*exp(log(mpf(30))*(mpf(i)/120-1));v=L1(D,sg)
            if v>0:npos+=1
            if v>m2[0]:m2=(v,sg)
        lt,v=golden(lambda l:L1(D,exp(l)*pba),log(m2[1]/pba/2),log(m2[1]/pba*2),it=60)
        if v>m2[0]:m2=(v,exp(lt)*pba)
        v,sg=m2;qp=p*(1-sqrt(1-sg));Kp,gm=Gmax(D)
        print(a,b,rho,name,'| n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],3),'R',mp.nstr(D['R'],4),'pba',mp.nstr(pba,3),'| 양수',npos,'|',mp.nstr(m1,4),'|',mp.nstr(v,6),'| tt',mp.nstr(sg/pba,6),'(',mp.nstr(ts,6),') | q+p',mp.nstr(qp,3),'| b(q+p)',mp.nstr(b*qp,3),
              '|',mp.nstr(v*b*b,6),'|',mp.nstr(gm*b*b,6),'|',mp.nstr(-(1-D['V']*D['t']**2)*(p*D['b0']/D['t'])**2/4,6),flush=True)
print('sec',round(time.time()-t0,1))
