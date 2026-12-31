"""U_1, U_2 (띠 경계) 의 독립 대조. 정의에서 바로: 공분산은 xi(x.y) 의 방향미분을 점 배치로 직접 만들고, (y,h,l,rho) 에 대한 sup 을 원문제로 찾는다.
쌍대 상한 edgeU 는 이 값 이상이어야 한다. (비인증 부동소수점, cert_y 의 S 행렬 코드를 쓰지 않는다)"""
import sys,numpy as np;from scipy.optimize import minimize
from cert_yi import *
def th(x,V):
    x=abs(x)
    if x<=2*V**.5:return x*x/4/V-.5+.5*np.log(V)
    t=(x-(x*x-4*V)**.5)/2/V;return V*t*t/2-np.log(t)
def prim(c,p,k,E,sg,xs,hs=None):
    r=np.sqrt(p-k*k);tau=np.array([1.,0]);e=np.array([0,1.]);z=k*tau+r*e;f=lambda j,q:sum(a*np.prod([n-i for i in range(j)])*q**(n-j) for n,a in c.items() if n>=j)
    zh=z/np.sqrt(p);xh=(r*tau-k*e)/np.sqrt(p);D=[(tau,None),(tau,tau),(tau,e),(z,None),(z,zh),(z,xh)]   # (점, 미분 방향)
    def cov(a,b):
        (x,u),(y,w)=a,b;q=x@y
        if u is None and w is None:return f(0,q)
        if w is None:return f(1,q)*(u@y)
        if u is None:return f(1,q)*(w@x)
        return f(1,q)*(u@w)+f(2,q)*(u@y)*(w@x)
    S=np.array([[cov(a,b) for b in D] for a in D]);Si=np.linalg.inv(S);B=f(2,1.);V=f(2,p);base=1+np.log(r*r)/2-np.log(f(1,p)-f(1,k)**2)/2
    def T(x):
        y,h,l,rho=x;d=np.array([E,y,0,h,l,rho]);mu=(r*l-k*rho)/np.sqrt(p)/r;return base+th(y,B)+th(mu,V)-d@Si@d/2
    con=[dict(type='ineq',fun=lambda x:-sg*(-1)*x[3] if False else sg*x[3]),dict(type='ineq',fun=lambda x:(r*x[2]-k*x[3])/np.sqrt(p)/r-2*V**.5)]
    if hs is not None:con.append(dict(type='ineq',fun=lambda x:hs-x[1]))   # h<=h* : S_p 의 바닥값
    best=-9
    for x0 in xs:
        m=minimize(lambda x:-T(x),x0,constraints=con,method='SLSQP',options=dict(maxiter=800,ftol=1e-14))
        if all(q['fun'](m.x)>=-1e-8 for q in con):best=max(best,-m.fun)
    return best
if __name__=='__main__':
    rng=np.random.default_rng(0);bad=0
    for a,b,cc,ps in((4,40,'0.15',(.9,.9098)),(4,40,'0.1',(.9235,.926)),(4,60,'0.12',(.922,)),(3,40,'0.15',(.85,.864)),(3,30,'0.25',(.8,)),(4,150,'0.04',(.95625,))):
        C={a:A(1),b:num(cc)}
        for p in ps:
            X=Box(C,A(p),num('0.000001'));y=X.b;f=lambda z:float(z.mid());c={k:f(v) for k,v in y.s.c.items()}
            for kap,sg in((-.05,-1),(-.02,-1),(.01,1)):
                x0=np.array([f(y.y),f(y.h),f(y.l),0]);P=prim(c,p,p+kap,f(y.E),sg,[x0*(1+.12*rng.normal(size=4))+np.array([0,0,0,sg*.3*rng.random()]) for _ in range(16)],f(y.h))-f(y.T)
                D=f(X.edgeU(A(int(kap*1000))/1000,sg));ok=P<=D+1e-7;bad+=not ok;print(a,b,cc,p,kap,'원문제 sup-T %+.7f  쌍대-T %+.7f  차이 %.1e %s'%(P,D,D-P,'' if ok else '어긋남'),flush=True)
    print('어긋남',bad)
