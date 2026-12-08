"""Cross-spectral entropy dual for a compact free Jacobi continuation of a tagged spin."""
import numpy as np
from functools import lru_cache
from scipy.optimize import root
from scipy.special import roots_chebyu
@lru_cache(maxsize=12)
def measure(m,v,a,t,n):
    y,w=roots_chebyu(n)
    x=2*y;w=w*2/np.pi
    amp=y-1j*np.sqrt(1-y*y)
    g=v*t/np.abs((x-m)*(x-a-t*amp)-v)**2
    # Shift and scale polynomials to use their regular row constraints near upper contact.
    L=np.array([np.ones_like(x),(x-m)/np.sqrt(v),(x-m)**2/v])
    B=L*g
    return x,w,g,B

def dual(c,B,w):
    z=c@B
    rad=np.hypot(1,2*z)
    u=2*z/(1+rad)
    psi=(rad-1-np.log((1+rad)/2))/2
    return w@psi,B@(w*u),(B*(2*w/(rad*(1+rad))))@B.T

def stats(q,x,y,m,v):
    s=np.array([1.,-1.]);Q=1+s*q
    alpha=s*x/np.sqrt(Q)
    rho=1+s*y-alpha**2
    M=m+np.sqrt(v/Q)*alpha
    var=v*rho/Q
    return np.sum(M**2/4+(var-1-np.log(var))/2)-(m*m/2+v-1-np.log(v))-.5*np.log(1-q*q)
def eval_gate(q,A,C,m,v,a,t=1.,n=260,init=None):
    _,w,g,B=measure(m,v,a,t,n)
    target=np.array([q,A,C])
    if init is None:init=np.zeros(3)
    fit=root(lambda c:dual(c,B,w)[1]-target,init,jac=lambda c:dual(c,B,w)[2],tol=2e-9)
    c=fit.x
    gap=np.max(np.abs(dual(c,B,w)[1]-target))
    h=1e-20
    if gap>1e-7 or not np.isfinite(stats(q,A,C,m,v)):
        raise ValueError('noninterior dual trial')
    G=stats(q,A,C,m,v)+dual(c,B,w)[0]-c@target
    grad=np.array([stats(q,A+1j*h,C,m,v).imag/h,stats(q,A,C+1j*h,m,v).imag/h])-c[1:]
    return G,grad,c,gap
if __name__=='__main__':
    import sys
    sys.path.insert(0,__file__.split('compact-spectrum')[0]+'deep-lower')
    from rayleigh import gate
    for (m,v,a,t) in [(1.51,.537,-.139,1.),(1.514,.55089,-.13848,1.),(1.516,.549,-.145,1.)]:
        print('upper pivot',2-a-t-v/(2-m))
        for n in [260,580,1500]:
            xx,w,g,B=measure(m,v,a,t,n)
            print(n,'mass',w@g,'q2 coefficient',-1/(2*(w@g**2)))
        for q,x,y in [(.5,.15,.19),(.85,.1,.55),(.89,.065,.67)]:
            try:
                G,gr,c,gap=eval_gate(q,x,y,m,v,a,t,580)
                print(q,x,y,'relative pair gate',G,'single Rayleigh',gate(q,x,y,m,v,a)[0], 'dual',c)
            except ValueError:pass
