"""Physical Gaussian coordinates, direct two-field moments, and band cost quadrature."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from numpy.polynomial.legendre import leggauss
import mpmath as mp

def raw(t,j):
    return quad(lambda x: x**j*math.exp(t*x-x*x/2),0,28,epsabs=2e-13,epsrel=4e-14)[0]

def fixedpoint(t):
    z=raw(t,0)
    m=raw(t,1)/z
    return m+raw(t,2)/z-m*m-2

def field_quartic(x,wt,v):
    X=x[:,None]
    Y=x[None,:]
    B=X+Y+X*Y
    p=wt[:,None]*wt[None,:]
    psi=(1+v)*(x+(x*x-v)/2)
    return (wt@psi**2-(p*B**3).sum()/6-
            ((p*B**4).sum()-3*((p*B**2).sum())**2)/24)

def constants():
    t=brentq(fixedpoint,1,1.3,xtol=1e-15)
    m=raw(t,1)/raw(t,0)
    v=2-m
    leg,w=leggauss(100)
    x=14*(leg+1)
    prob=14*w*np.exp(t*x-x*x/2)/raw(t,0)
    T=field_quartic(x-m,prob,v)
    x=14*leg
    prob=14*w*np.exp(-x*x/(2*v))/math.sqrt(2*math.pi*v)
    G=field_quartic(x,prob,v)
    C=1/6+G-T
    opt=minimize_scalar(lambda s: math.log(-math.log1p(-s*s))-4*math.log(s),
                        bounds=(.01,.9999),method='bounded',
                        options={'xatol':1e-15})
    assert opt.success
    K=(3*math.pi*C*math.exp(-opt.fun))**(2/3)
    third=quad(lambda h:(h-m)**3*math.exp(t*h-h*h/2),0,28)[0]/raw(t,0)
    dp=2*(1+third/v)/v**2
    upper=.3*v*K
    method=v*K*(3/11)*(8/11)**(8/3)/2
    ref=(.02946791780433047,.23388264761570474,.04600944460011745,
         .0089457573679448649,50.340801395766213,9.7879163486636656)
    values=(C,K,upper,method,upper*dp**(11/3),method*dp**(11/3))
    assert max(abs(a-b) for a,b in zip(values,ref))<1.1e-9
    print('independent physical integrals',values,'best fraction',opt.x)
    return v,K

def one_state(v,K):
    # Fix m_c while perturbing v by the exact inverse edge-mass formula.
    mp.mp.dps=54
    d=mp.mpf(str(v))
    K=mp.mpf(str(K))
    for s in ('1e-3','1e-5','1e-8'):
        p=mp.mpf(s); b=K*p**(mp.mpf(8)/3)
        r=1-d/(1-p)
        v0=d*(1+(d*p)/(1-p))
        assert abs(r-(2-d-v0/d))<mp.mpf('1e-48')
        cutoff=2*mp.asin(mp.sqrt(b)/2)
        def y(th): return 4*mp.sin(th/2)**2
        def pol(th): return y(th)*((1-r)**2+r*y(th))/d
        def base(th): return 2*mp.sin(th)**2/mp.pi
        def nat(th): return 2*d*mp.cos(th/2)**2/(mp.pi*((1-r)**2+r*y(th)))
        def band(func): return cutoff*mp.quad(lambda z:func(z*cutoff),[0,1])
        def shape(th): return max(0,min(1,(1-y(th)/b)/p))
        # Subdivide the continuous linear rim explicitly.
        rim=2*mp.asin(mp.sqrt(b*(1-p))/2)
        def spread(func):
            def scaled(u,left,right): return func(left+u*(right-left))*(right-left)
            return sum(mp.quad(lambda u:scaled(u,l,r0),[0,1]) for l,r0 in [(0,rim),(rim,cutoff)])
        c=1/pol(cutoff)
        height=(p+band(nat)-c*band(base))/spread(lambda th:base(th)*shape(th))
        def test(th): return c+height*shape(th)
        def gap(j):
            return p*2**j+spread(lambda th:(2*mp.cos(th))**j*(nat(th)-test(th)*base(th)))
        c1,c2=gap(1),gap(2)
        def corr(th):
            x=2*mp.cos(th)
            return c1*x+c2*(x*x-1)
        def kl_inner(th):
            if not th:return 0
            val=pol(th)*(test(th)+corr(th))
            return (val-1-mp.log(val))*base(th)
        def kl_outer(th):
            inc=pol(th)*corr(th)
            return (inc-mp.log1p(inc))*base(th)
        loss=(spread(kl_inner)+mp.quad(kl_outer,[cutoff,.2,1,mp.pi]))/2
        scaled_loss=loss/p**(mp.mpf(11)/3)
        print('p',s,'normalized single loss',mp.nstr(scaled_loss,15),flush=True)
    assert abs(float(scaled_loss)-float(3*d*K/10))<.0015

if __name__=='__main__':
    assert __debug__
    v,k=constants()
    one_state(v,k)
