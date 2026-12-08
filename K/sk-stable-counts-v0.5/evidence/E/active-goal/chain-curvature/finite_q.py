"""Compute two row entropy saddles and Gaussian channels at finite q."""
from math import log,sqrt
import numpy as np
from scipy.special import roots_legendre,logsumexp
from scipy.optimize import root
from scipy.linalg import solve_triangular
from quartic import one,mills,brentq,tail_cost,row

def entropy(q,m,v,z,truncated):
    d=2-m
    lo=-m if truncated else -10*sqrt(v)
    hi=10 if truncated else 10*sqrt(v)
    t,w=roots_legendre(70);x=lo+(hi-lo)*(1+t)/2
    wp=np.log(w)-(x+m-z)**2/2 if truncated else np.log(w)-x*x/(2*v)
    wp-=logsumexp(wp)
    a,b=np.broadcast_arrays(x[:,None],x[None,:]);lw=(wp[:,None]+wp).reshape(-1)
    X=np.array([(a+b).ravel(),(a*a+b*b-2*v).ravel()])
    Y=np.array([X[0],(a*b).ravel()])
    target=np.array([0.,0.,2*d*q,d*d*q])
    stats=[np.vstack((X,s*Y)) for s in (1,-1)]
    def calc(t,full=False):
        obj=t@target;der=target.copy()
        for w,S in zip(((1+q)/2,(1-q)/2),stats):
            ww=lw+t@S;logz=logsumexp(ww)
            der-=w*(S@np.exp(ww-logz));obj-=w*logz
        return obj if full else der
    sol=root(calc,[0,0,q*d/v,q*d*d/v**2],tol=5e-12)
    assert max(abs(calc(sol.x)))<1e-11
    return calc(sol.x,True)

def channel(m,v,L,eta=0.,beta=0.):
    d=2-m;s=v/d-1;r=[0]+[s/(1+(j-1)*s) for j in range(1,L+2)]
    A=np.array([m]+[r[j+1]-r[j] for j in range(1,L)]+[-r[L],0.])
    B=np.array([v]+[1-r[j+1]**2 for j in range(1,L)]+[1.])
    A[L]-=eta;B[L]+=beta
    J=np.diag(A)+np.diag(np.sqrt(B),k=1)+np.diag(np.sqrt(B),k=-1)
    y=np.r_[1.,[sqrt(d/((1+(j-1)*s)*(1+j*s))) for j in range(1,L+1)],0.]
    y[-1]=(1+eta)*y[-2]/sqrt(1+beta); yy=np.outer(y,y)
    def cost(q):
        ch=np.linalg.cholesky(np.eye(len(A))+q*yy)
        v=solve_triangular(ch,J+2*q*yy,lower=True)
        jac=solve_triangular(ch,v.T,lower=True).T
        a=jac.diagonal()[:-1];b=jac.diagonal(1)**2
        return float(sum((a*a)/4+(b-1-np.log(b))/2))
    return cost
for e,L in [(.68,1),(.68,128),(.674,16)]:
    m=2*e;v=one(e);s=v/(2-m)-1;C=channel(m,v,L)
    z=brentq(lambda z:z+mills(z)-m,-2,2)
    obs=[]
    for q in (.012,.008,.006):
        ig=entropy(q,m,v,z,False);it=entropy(q,m,v,z,True)
        spin=-((1+q)*np.log1p(q)+(1-q)*np.log1p(-q))/2
        excess=spin+ig-it-(C(q)+C(-q)-2*C(0))
        obs.append(excess/q**4)
    # Richardson using the two most separated q. Finite-window calculation is
    # independent of analytic Taylor and rational terminal formulas.
    estimate=(4*obs[2]-obs[0])/3
    reference=row(m,v)-tail_cost(m,s,L)
    assert abs(estimate-reference)<9e-4,(e,L,estimate,reference)
    print(e,L,'finite-q ratios',obs,'extrapolated',estimate,'quartic',reference)

for e,L,eta,beta in [(.68,12,.017,.005),(.69,6,.024,-.018),(.673,16,.004,.004)]:
    m=2*e;d=2-m;v=one(e);s=v/d-1;q=s/4;C=channel(m,v,L,eta,beta)
    k=1+d*L/(1+L*s);a=d/((1+(L-1)*s)*(1+L*s));h=(1+eta)**2/(1+beta)
    def correction(q):
        t=a*q/(1+k*q)
        return ((1+2*eta-beta)*t-(1+eta)**2*t*t/2-np.log1p(h*t))/2
    exact=np.log1p(-q*q)/2+correction(q)+correction(-q)
    actual=C(q)+C(-q)-2*C(0)
    assert abs(actual-exact)<1e-14
    print('detuned rank-one Gram',e,L,q,eta,beta,actual,exact)
