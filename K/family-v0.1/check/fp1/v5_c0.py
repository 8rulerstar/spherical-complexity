"""4절 (C0). (4.2) sigma_tau 의 닫힌 식 대 정의 (4.1) (공분산 행렬로 조건부 평균을 직접 계산, d_e^2 f(tau) 는 e.grad f 의 중심 차분),
(4.4) sigma_tau eps + rho t0 의 크기, (4.6) t^2 v - w, (4.9) Sigma(E,y) - T - (1/2) log(1/eps) - c_Sig 의 크기."""
from lib import *
mp.dps=60
def stau_direct(q):
    """정의대로: 자료 (f, grad f)(tau), (f, grad f)(z) (평면 안 2차원) 가 주어졌을 때 d_e^2 f(tau) 의 조건부 평균 - y + m (B - v^2 (p-p^2)/(a'-a'^2))."""
    p=q.p;X=q.X;tau=[mpf(1),mpf(0)];z=[p,sqrt(p-p*p)];one=mpf(1);zero=mpf(0)
    F=[(tau,one,[zero,zero]),(tau,zero,[one,zero]),(tau,zero,[zero,one]),(z,one,[zero,zero]),(z,zero,[one,zero]),(z,zero,[zero,one])]
    d=matrix([q.E,q.y,0,q.h,q.la*z[0],q.la*z[1]])
    S=matrix(6)
    for i in range(6):
        for j in range(6):S[i,j]=cov(X,F[i],F[j])
    de=mpf(10)**-20;tp=[one,de];tm=[one,-de];e=[zero,one]
    c=matrix([(cov(X,(tp,zero,e),F[j])-cov(X,(tm,zero,e),F[j]))/(2*de) for j in range(6)])
    mean=(c.T*lu_solve(S,d))[0]
    return mean-q.y+q.m*(q.B-q.v**2*(p-p*p)/(q.ap-q.ap**2))
print('열: a rho b 점 n R | sigma_tau eps (닫힌 식), -rho t0 | 닫힌 식-정의 (상대) | (sig eps + rho t0)/(eps + R e^-R) | t^2 v, w, (t^2v-w)/(eps+b e^-R) | Sig(E,y)-T, (1/2)log(1/eps)+c_Sig, 차/(eps+1/R+R e^-R/n^2) | b0')
mx={}
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8')):
    for b in (2560,10**5,10**8,10**14,10**24):
        pts=[('T0',eps_at(a,rho,b,'T',0))]+[('n'+s,eps_at(a,rho,b,'n',s)) for s in ('.3','.9','.99')]
        for name,eps in pts:
            if eps is None:continue
            q=Q(a,rho,b,eps);r=q.rho;p=q.p;R=q.R
            st=q.v*p*(q.t+q.m+eps*q.b0+2*q.t*eps/p)-1/q.m-q.m*q.v**2*p*eps/(q.ap*(1-q.ap))
            rel=None
            if R<400:
                mp.dps=int(float(R)/2.3)*2+100;q2=Q(a,rho,b,eps);p2=q2.p
                st2=q2.v*p2*(q2.t+q2.m+eps*q2.b0+2*q2.t*eps/p2)-1/q2.m-q2.m*q2.v**2*p2*eps/(q2.ap*(1-q2.ap))
                rel=(st2-stau_direct(q2))/abs(st2);mp.dps=60
            e4=(st*eps+r*q.t0)/(eps+R*exp(-R))
            tv=q.t**2*q.v;e6=(tv-q.w)/(eps+b*exp(-R))
            Q2=((1+q.B)*q.E**2-2*q.E*q.y+q.xi1*q.y**2)/(q.xi1*(1+q.B)-1)
            Sg=mpf(1)/2+q.B*q.m**2/2-log(q.m)-Q2/2
            cS=log(r)/2+q.w/4-q.h0**2/(2*q.al)
            e9=(Sg-q.T-log(1/eps)/2-cS)/(eps+1/R+R*exp(-R)/q.n**2)
            for k_,x_ in (('sig',e4),('tv',e6),('Sig',e9)):mx[k_]=max(mx.get(k_,0),abs(x_))
            assert st<0 and tv<1 and q.b0>0 and Sg>q.T
            print(a,rho,'1e%.1f'%float(mp.log10(b)),name,N(q.n,3),N(R,4),'|',N(st*eps,6),N(-r*q.t0,6),'|',N(rel,2) if rel is not None else '-','|',N(e4,3),'|',N(tv,5),N(q.w,5),N(e6,3),'|',N(Sg-q.T,5),N(log(1/eps)/2+cS,5),N(e9,3),'|',N(q.b0,4),flush=True)
print('비의 최댓값',{k:N(v,3) for k,v in mx.items()},'| 모든 점에서 sigma_tau<0, t^2 v<1, b0>0, Sigma(E,y)>T')
