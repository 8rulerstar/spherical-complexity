"""삼중점 (z, tau, tau') 축소 모형의 닫힌 꼴과 정확한 L2 의 대조.
L2_red(q) = (1/2) log(1-c^2) - (1/2) log(1-kap^2) + v0' Sig0^{-1} v0 - v' Sig+^{-1} v,
kap = (xi'(q)-A_p)/(1-A_p), A_p = (1-rho) p^(a-1), xi'(q) = (1-rho) q^(a-1) + rho q^(b-1),
v = (F-h, g, -mu_1, -mu_n), v0 = (F-h, g, -mu_e), F = (bE-y)/(b-a), g = (y-aE)/(b-a), mu_w = (a h/sqrt p)(w.e1),
Sig+ = [a 차 부분: z 자료를 조건으로 한 핵 k(x,y) = al[(x.y)^a - P^a - a P^(a-1)(x.y-P)], P = x1 y1, 의 (값, t1 미분, n 미분) 블록, tau-tau 와 tau-tau' 의 합]
     + [b 차 부분 rho [[(1+q^b)/b, q^(b-1) sqrt(1-q^2), 0],[., 1-q^b+(b-1)q^(b-2)(1-q^2), 0],[0,0,1+q^(b-1)]] (g, t1 미분, n 미분)].
Sig0 = 한 점 판 (값, e 미분): a 차 핵 블록 + diag(rho/b, rho).
인자: a rho x b"""
from common import *
def dot(u,w):return sum(a*b for a,b in zip(u,w))
def kern(al,a,x,v,y,w):   # v, w: None (값) 또는 미분 방향
    Q=dot(x,y);P=x[0]*y[0]
    if v is None and w is None:return al*(Q**a-P**a-a*P**(a-1)*(Q-P))
    if v is None:return al*a*((Q**(a-1)-P**(a-1))*dot(x,w)-(a-1)*P**(a-2)*(Q-P)*x[0]*w[0])
    if w is None:return kern(al,a,y,None,x,v)
    return al*a*((a-1)*(Q**(a-2)*dot(v,y)-P**(a-2)*v[0]*y[0])*dot(x,w)+(Q**(a-1)-P**(a-1))*dot(v,w)
                 -(a-1)*(a-2)*P**(a-3)*v[0]*y[0]*(Q-P)*x[0]*w[0]-(a-1)*P**(a-2)*(dot(v,y)-v[0]*y[0])*x[0]*w[0]-(a-1)*P**(a-2)*(Q-P)*v[0]*w[0])
def L2red(D,q,parts=False):
    a,b,rho,p,eps=D['a'],D['b'],D['rho'],D['p'],D['eps'];al=(1-rho)/a;h,E,y=D['h'],D['E'],D['y']
    F=(b*E-y)/(b-a);g=(y-a*E)/(b-a);c=(q-p)/eps;Ap=(1-rho)*p**(a-1);xq=(1-rho)*q**(a-1)+rho*q**(b-1);kap=(xq-Ap)/(1-Ap)
    sp=sqrt(p);r=sqrt(eps);co=sqrt((1+c)/2);si=sqrt((1-c)/2)
    tau=[sp,r*co,r*si];tau2=[sp,r*co,-r*si];s1=sqrt(1-q*q)
    t1=[(u-q*w)/s1 for u,w in zip(tau2,tau)];t2=[(u-q*w)/s1 for u,w in zip(tau,tau2)]
    n=[tau[1]*tau2[2]-tau[2]*tau2[1],tau[2]*tau2[0]-tau[0]*tau2[2],tau[0]*tau2[1]-tau[1]*tau2[0]];n=[u/s1 for u in n]
    fa=[None,t1,n];fb=[None,t2,n]
    Sa=matrix(3)
    for i in range(3):
        for j in range(3):Sa[i,j]=kern(al,a,tau,fa[i],tau,fa[j])+kern(al,a,tau,fa[i],tau2,fb[j])
    Sg=rho*matrix([[(1+q**b)/b,q**(b-1)*s1,0],[q**(b-1)*s1,1-q**b+(b-1)*q**(b-2)*(1-q*q),0],[0,0,1+q**(b-1)]])
    S=matrix(4);ia=[0,2,3];ig=[1,2,3]
    for i in range(3):
        for j in range(3):S[ia[i],ia[j]]+=Sa[i,j];S[ig[i],ig[j]]+=Sg[i,j]
    mu=lambda w:a*h/sp*w[0]
    v=matrix([F-h,g,-mu(t1),-mu(n)]);Qt=(v.T*lu_solve(S,v))[0]
    # 한 점
    z=[sp,mpf(0),mpf(0)];e=[(u-p*w)/sqrt(p-p*p) for u,w in zip(z,tau)];f0=[None,e]
    S0=matrix(3);i0=[0,2]
    for i in range(2):
        for j in range(2):S0[i0[i],i0[j]]=kern(al,a,tau,f0[i],tau,f0[j])
    S0[1,1]+=rho/b;S0[2,2]+=rho
    v0=matrix([F-h,g,-mu(e)]);Q0=(v0.T*lu_solve(S0,v0))[0]
    vol=log(1-c*c)/2-log(1-kap*kap)/2
    if parts:return vol,Q0,Qt,S,v,S0,v0
    return vol+Q0-Qt
if __name__=='__main__':
    a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4]);D=setup(a,rho,x,b);eps=D['eps'];p=D['p'];R=D['R']
    print('# a',a,'rho',rho,'x',x,'b',b,'n',mp.nstr(D['n'],6),'p^b',mp.nstr(p**b,3),'p^(b/2)',mp.nstr(p**(mpf(b)/2),3),'Euler',mp.nstr(D['la']*p-a*D['h'],3),flush=True)
    for c in ['-.999','-.99','-.9','-.5','-.1','.1','.3','.6','.9','.99']+[1-mpf(s)/R for s in('30','10','3','1','.3','.01')]:
        c=mpf(c)
        if not -1<c<1:continue
        q=p+eps*c;ex=L2(D,q);rd=L2red(D,q)
        print(a,rho,x,b,'c',mp.nstr(c,8),'r',mp.nstr((1-c)*R,5),'L2',mp.nstr(ex,12),'L2red',mp.nstr(rd,12),'diff',mp.nstr(ex-rd,3),flush=True)
