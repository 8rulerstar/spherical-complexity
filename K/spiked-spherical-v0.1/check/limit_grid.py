"""At every stationary point of the replica formula: build the closed core from the explicit solution, feed it to the independent covariance code core2.py.
Columns: residual of the 10 equations, F-replica, sup of F over positions minus F (multi-start), local pair curvature sign, spectral radius of the linearised overlap iteration."""
import sys,numpy as np,sympy as sp
from scipy.optimize import minimize
from core2 import C2,eqs
from replica import quenched
import limit_check as L
np.seterr(all='ignore'); p=3
x1,x2,k,dS,mu,c,quad=L.pieces(p); s0=sp.solve([sp.diff(quad,z) for z in (L.t,L.dl,L.th)],[L.t,L.dl,L.th],dict=True)[0]
sol=sp.lambdify((L.q,L.m,L.S,L.E),[s0[L.t],s0[L.dl],s0[L.th]])
def params(m,E,r,q):
    t,dl,th=map(float,sol(q,m,r*m**p,E)); ka=p-p*q**(p-1); cc=1/ka-th*th/(1-q); f1,f2,f3=p*q**(p-1),p*(p-1)*q**(p-2),p*(p-1)*(p-2)*q**(p-3)
    # D-delta^2 = c^2 f1-2 c th f2 t+th^2 (f3 t^2+f2 D)
    D=(dl*dl+cc*cc*f1-2*cc*th*f2*t+th*th*f3*t*t)/(1-th*th*f2); return t,dl,th,cc,D,(f1,f2,f3)
def one(m,E,q,val,r=1.5,seed=0):
    t,dl,th,cc,D,(f1,f2,f3)=params(m,E,r,q); z=np.array([0,th,1-q,0,-cc,th,dl,q,t,D]); T=C2(p,r,m,E,z); res=np.abs(eqs(z,p,r,m,E)).max(); F0=T.F([T.x[1:]])
    rg=np.random.default_rng(seed); best=F0
    for i in range(12):
        y=rg.normal(size=3); y*=np.sqrt(1-m*m)*rg.uniform(.1,.95)/np.linalg.norm(y); o=minimize(lambda y:-T.F([y]),y,method='BFGS'); best=max(best,-o.fun)
    pr=max(T.F([T.x[1:]]*2,rho)-2*F0 for rho in np.r_[np.linspace(-.95,-.02,25),np.linspace(.02,.95,25)])
    for i in range(5):
        y1,y2=[T.x[1:]+rg.normal(size=3)*.25 for _ in 'ab']; z0=np.r_[y1,y2,rg.normal()*.8]
        o=minimize(lambda z:-T.F([z[:3],z[3:6]],np.tanh(np.clip(z[6],-6,6))),z0,method='BFGS',options=dict(maxiter=120)); pr=max(pr,-o.fun-2*F0)
    R=np.array([[1-q,th],[th,-cc]]); f4=0.; J=np.zeros((4,4))
    for j,dC in enumerate(np.eye(4)):
        a,b,b2,e=dC; dM=np.array([[(f4*t*t+f3*D)*a+f3*t*(b+b2)+f2*e, f3*t*a+f2*b2],[f3*t*a+f2*b, f2*a]]); J[:,j]=(R@dM@R).ravel()[[0,1,2,3]]
    return res,F0-val,best-F0,pr,max(abs(np.linalg.eigvals(J)))
if __name__=='__main__':
    m=float(sys.argv[1])
    for E in np.arange(-.4,1.61,.2):
        for q,v in quenched(m,3,1.5,E):
            if v>0:
                try: print('%.2f %.1f q %.4f v %.5f | eqs %.0e F-v %+.0e sup-F %+.2e pair %+.2e radius %.3f'%(m,E,q,v,*one(m,E,q,v)))
                except Exception as e: print('%.2f %.1f q %.4f v %.5f | failed %s'%(m,E,q,v,e))
