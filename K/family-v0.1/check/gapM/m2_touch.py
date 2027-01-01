"""(2) [E] 명제 3.2, 3.3 을 이 족에서 정의로부터 직접 재검증.
정의: [E] (2.1) 의 K (identities.K: 점의 좌표와 공분산을 성분별로 만든 것), [E] (3.4) 의 공분산 (identities.cov).
출력 열: 전제 (n, w=t^2 v, b0, T), 관계식 (3.2) 잔차, 원천 l 의 정류성 (g(tau)-E, grad g(tau)-y tau, g(z)-h, grad g(z)-lam z),
S^{-1} d 가 l 의 계수와 같은지, c(h,lam), dc/dlam, dc/dh+b0, T(E,y,p,h,l,0)-T, dT/dy, dT/dk, L1(0), L1'(0), L2(p), dL2/dq(p), eps^2 L2''(p) 대 -(1-w)."""
import sys,time
from mlib import *
t0=time.time()
PTS=[(a,rho,b,tag) for a in(3,4,8) for b in(2560,163840) for rho,tag in(('.5','T0'),('.5','n.9'),('.2','n.6'),('.8','n.99'))]
worst={}
def rec(k,x,scale=1):
    x=abs(x)/abs(scale);worst[k]=max(worst.get(k,mpf(0)),x);return nstr(x,2)
for a,rho,b,tag in PTS:
    D=point(a,rho,b,tag,extra=110)
    if D is None:print(a,rho,b,tag,'점 없음');continue
    xi,p,eps=D['X'],D['p'],D['eps'];t,m,be,b0,E,T,h,la,y,u=[D[k] for k in('t','m','be','b0','E','T','h','la','y','u')]
    A,v,X0,X1,B=xi(1,p),xi(2,p),xi(0,p),xi(0,mpf(1)),xi(2,mpf(1));w_=m/eps;s=be+w_
    out=['a %d rho %s b %d %s dps %d | R %s n %s w %s b0 %s T %s xi1(1)-1 %s'%(a,rho,b,tag,mp.dps,nstr(D['R'],5),nstr(D['n'],5),nstr(D['w'],5),nstr(b0,4),nstr(T,4),nstr(xi(1,mpf(1))-1,1))]
    # (3.2) 관계식
    rel=max(abs(b0*A+A*t/p-1/t),abs(m*t-eps/(1-A)),abs(s*eps-t),abs(s*(1-A)-1/m),abs(w_*(1-A)-1/t))
    out.append('rel(3.2) %s'%rec('rel',rel))
    # 원천의 정류성: 2차원 좌표 tau=(1,0), z=(p, sqrt(p-p^2))
    tau=[mpf(1),mpf(0)];z=[p,sqrt(p-p*p)];x=[tau[0]-z[0],tau[1]-z[1]];om=[t/p*z[i]-s*x[i] for i in range(2)]
    src=[((tau,be,[w_*x[0],w_*x[1]])),((z,b0-be,om))]
    def gval(Y,c,wv):return sum(cov(xi,(Y,c,wv),S_) for S_ in src)
    e=[[mpf(1),mpf(0)],[mpf(0),mpf(1)]];Z2=[mpf(0),mpf(0)]
    r1=abs(gval(tau,mpf(1),Z2)-E);r2=max(abs(gval(tau,mpf(0),e[j])-y*tau[j]) for j in range(2))
    r3=abs(gval(z,mpf(1),Z2)-h);r4=max(abs(gval(z,mpf(0),e[j])-la*z[j]) for j in range(2))
    out.append('원천: g(tau)-E %s grad(tau) %s g(z)-h %s grad(z) %s'%(rec('src',r1,E),rec('src',r2,y),rec('src',r3,h),rec('src',r4,la)))
    # S^{-1} d 가 원천의 계수인지 (쌍, k=p)
    F=[(tau,mpf(1),Z2),(tau,mpf(0),e[0]),(tau,mpf(0),e[1]),(z,mpf(1),Z2),(z,mpf(0),e[0]),(z,mpf(0),e[1])];S=matrix(6)
    for i in range(6):
        for j in range(6):S[i,j]=cov(xi,F[i],F[j])
    d=matrix([E,y*tau[0],y*tau[1],h,la*z[0],la*z[1]]);co=lu_solve(S,d);cl=[be,w_*x[0],w_*x[1],b0-be,om[0],om[1]]
    out.append('S^-1 d - 계수 %s'%rec('coef',max(abs(co[i]-cl[i]) for i in range(6)),max(abs(c) for c in cl)))
    Q2=(d.T*co)[0];out.append('Q2-(be(E-h)+b0 h+2+B m^2+v t^2) %s'%rec('Q2',Q2-(be*(E-h)+b0*h+2+B*m*m+v*t*t),Q2))
    # K 로: 한 점, 쌍
    one=lambda h_,l_:K(xi,[[sqrt(p)]],[h_],[l_]);two=lambda k,y_:K(xi,pair(k,p),[E,h],[y_,la])
    st=mpf(10)**(-mp.dps//4);d1=lambda f,x_:(f(x_+st)-f(x_-st))/(2*st)
    out.append('c(h,lam) %s dc/dlam %s dc/dh+b0 %s'%(rec('c',one(h,la)),rec('c_lam',d1(lambda l_:one(h,l_),la)),rec('c_h',d1(lambda h_:one(h_,la),h)+b0,b0)))
    out.append('T2-T %s dT/dy %s dT/dk %s (dT/dk 의 자연 크기 1/eps = %s)'%(rec('T',two(p,y)-T),rec('T_y',d1(lambda y_:two(p,y_),y)),rec('T_k',d1(lambda k:two(k,y),p)),nstr(1/eps,3)))
    L1=lambda q:K(xi,[[sqrt(p),mpf(0)],[q/sqrt(p),sqrt(p-q*q/p)]],[h,h],[la,la])
    L2f=lambda q:K(xi,triple(q,p),[h,E,E],[la,y,y])-2*two(p,y)+one(h,la)
    out.append('L1(0) %s L1p(0) %s'%(rec('L1',L1(mpf(0))),rec('L1p',d1(L1,mpf(0)))))
    l0=L2f(p);l1=d1(L2f,p);st2=eps*mpf(10)**(-mp.dps//6);l2=(L2f(p+st2)-2*l0+L2f(p-st2))/st2**2*eps**2
    out.append('L2(p) %s eps*dL2/dq(p) %s | eps^2 L2pp(p) %s, -(1-w) %s'%(rec('L2',l0),rec('L2p',eps*l1),nstr(l2,8),nstr(-(1-D['w']),8)))
    out.append('전제(n<1,w<1,b0>0,T>=0): %s'%('성립' if (D['n']<1 and D['w']<1 and b0>0 and T>-mpf(10)**-20) else '불성립(I_b 밖: T %s, w %s)'%(nstr(T,3),nstr(D['w'],4))))
    print(' | '.join(out),'| %.0fs'%(time.time()-t0),flush=True)
print('최악 잔차:',', '.join('%s %s'%(k,nstr(v,2)) for k,v in worst.items()))
