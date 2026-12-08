"""Independent numerical stationary equations from integration in sum and difference coordinates."""
import csv,math
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.special import roots_legendre, erf
from scipy.integrate import quad_vec
here=Path(__file__).absolute().parent
rt=math.sqrt(2*math.pi)

@lru_cache(None)
def rule(n,cut):
    x,w=roots_legendre(n)
    return (x+1)*cut/2,w*cut/2

def integral(fun,n):
    if n==0:return quad_vec(fun,0,math.inf,epsabs=2.e-13,epsrel=2.e-13)[0]
    x,w=rule(n,22.)
    return np.tensordot(fun(x),w,axes=([-1],[0]))

def one(e,n):
    def get(a):
        l,g=a
        def f(x):
            w=np.exp(-(x-e)**2/2+l*x+g*x*x)/rt
            return np.array([w,w*x,w*x*x])
        z,m,s=integral(f,n);M=4*e**2+2-2*e
        score=math.log(2)-e*e/2+math.log(z)-l*2*e-g*M
        return np.array([m/z-2*e,s/z-M]),score
    opt=root(lambda a:get(a)[0],[1,-.2],tol=1e-11)
    assert max(abs(get(opt.x)[0]))<8e-12
    return get(opt.x)[1]

def block(z,r,l,g,n):
    # U=(X+Y)/2, W=(X-Y)/2 are independent before cutting at U>=|W|.
    f=(1+r)/2;v=(1-r)/2
    p=1-4*g*v
    B=v/p
    def fn(u):
        b=u/np.sqrt(B)
        phi=np.exp(-b*b/2)/rt
        a=erf(b/math.sqrt(2.));c=B*(a-2*b*phi)
        h=np.exp(-(u-z)**2/(2*f)+2*l*u+2*g*u*u)/(rt*np.sqrt(f*p))
        sq=(u-z)**2
        dq=a*(r/(1-r*r)+sq/(1+r)**2)-c/(1-r)**2
        return h*np.array([a,u*a,u*u*a+c,dq])
    den,m,t,d=integral(fn,n)
    return math.log(den),m/den,t/den,d/den

def equations(e,q,x,n):
    a,b,l,g=x;w=(1+q)/2
    plus,mp,sp,dp=block(a,q,l,g,n)
    minus,mm,sm,dm=block(b,-q,l,g,n)
    M=2-2*e+4*e*e
    grad=np.array([mp-2*a,mm-2*b,w*mp+(1-w)*mm-2*e,w*sp+(1-w)*sm-M])
    dq=(plus-minus+math.log((1-w)/w))/2+w*dp-(1-w)*dm
    R=math.log(2)-w*math.log(w)-(1-w)*math.log(1-w)-(a*a+b*b)/2+w*plus+(1-w)*minus-4*e*l-2*g*M
    return grad,dq,R

def point(e,q,seed,n):
    opt=root(lambda x:equations(e,q,x,n)[0],seed,tol=1e-11)
    grad,s,R=equations(e,q,opt.x,n)
    assert max(abs(grad))<8e-11 and opt.x[-1]<0
    return opt.x,s,R-2*one(e,n)
def contact(n):
    def fn(v):
        e,q=v[-2:]
        grad,s,R=equations(e,q,v[:4],n)
        return np.r_[grad,s,R-2*one(e,n)]
    start=[.79,.41,1.35,-.32,.744,.74]
    sol=root(fn,start,tol=3e-12)
    assert max(abs(fn(sol.x)))<1e-10 and sol.x[3]<0
    return sol.x,fn(sol.x)
def main():
    raw=list(csv.DictReader((here/'energy-scan.csv').open()))
    assert len(raw)==1001
    with (here/'independent.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['type','e','q','delta','q_derivative','kkt_residual','integration'])
        for n in [240,0]:
            for e,q,start in [(.7,.8,[.8,.3,.7,-.12]),(.74,.8,[.8,.34,1.3,-.28]),(.75,.8,[.8,.34,1.5,-.34])]:
                x,s,d=point(e,q,start,n);old=next(r for r in raw if float(r['e'])==e)
                assert abs(float(old['delta_at_q_0.8'])-d)<2e-11
                w.writerow(['fixed',e,q,d,s,max(abs(equations(e,q,x,n)[0])),n or 'adaptive'])
                if e==.7:
                    assert -.040137900<d<-.040137898
                    assert not (d<-.04020)
                    print('fixed',n,e,q,d,'changed claim delta < -.04020 FAIL',flush=True)
            v,res=contact(n);e,q=v[-2:]
            assert abs(e-.74564467728127)<3e-12 and abs(q-.747551290266)<3e-10
            w.writerow(['contact',e,q,res[-1],res[-2],max(abs(res[:4])),n or 'adaptive'])
            dt=2e-5
            h=(point(e,q+dt,v[:4],n)[1]-point(e,q-dt,v[:4],n)[1])/(2*dt)
            de=(point(e+dt,q,v[:4],n)[2]-point(e-dt,q,v[:4],n)[2])/(2*dt)
            assert h<-.12 and h>-.14 and de>.7
            print('contact',n,e,q,'slope',de,'curvature',h,'changed claim curvature < -.14 FAIL',flush=True)
if __name__=='__main__':main()
