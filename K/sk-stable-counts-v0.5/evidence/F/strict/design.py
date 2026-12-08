"""Numerical design of a single common upper-band cosine test, independent of certifications."""
from math import exp, log, log1p, pi, sqrt
from scipy.optimize import brentq, minimize
from scipy.special import ndtr
import numpy as np

def parameters(e):
    m, d = 2*e, 2-2*e
    def mean(t):
        return t+exp(-t*t/2)/(sqrt(2*pi)*ndtr(t))
    def field(u):
        a=1+u*u/(1+u)/d
        t=brentq(lambda x:mean(x)-m*sqrt(a),0,3)
        return a,t,(1-mean(t)*(mean(t)-t))/a
    u=brentq(lambda u:field(u)[2]-d*(1+u),0,.6)
    a,t,v=field(u)
    return m,d,a,t,v,u/(u+d)

def common(b,k):
    beta=2*b**1.5/(3*pi)
    def objective(logvar):
        r,t,ng=np.exp(logvar)
        if max(r,t,ng)>.5: return 10.
        g=-ng; V=1/(1-2*g)
        mu=exp(-k*k*V/2);spread=(1+exp(-2*k*k*V))/2-mu*mu
        l=-g-.5*log1p(-2*g)-t*mu+spread*(np.expm1(2*t)-2*t)/4
        return (l+beta*log1p(2/r))/t+k*(1+k)*(1.001*r)**2/2
    init=np.log([.013*b**.25,.15*b**.5,.045*b**.5])
    o=minimize(objective,init,method='Nelder-Mead',options={'xatol':1e-9,'fatol':2e-15})
    return -o.fun,*np.exp(o.x)

def number(par,b,k,cut,x):
    m,d,a,t,v0,p0=par
    v,p,h=x
    if v<d or v>2*d or p<=0 or p>1 or p*(1+h*h/v)>1: return 1.
    r=m-v/d
    pv=1-d/(1-r); cap=d/(1-r)**2
    reg=d*sqrt(4-b)*sqrt(b)/(((1-r)**2+r*b)*pi)
    th=b/cap
    sk=max(0.,(th*(pv+reg-p) + th*th*(1-p)**2/2-b**1.5*2*(1+2*log(2))/(3*pi))/2)
    vv=(1-1/min(v/d,v0/d)**2)*((v-v0)/d)**2/4
    sr=sqrt(p);sc=sr*h/v;c2=1-p*(1+h*h/v)
    mu=sr*(1-h*m/v)+sc*t/sqrt(a)
    var=c2+sc*sc/a
    cf=np.real(np.exp(1j*k*mu-k*k*var/2)*ndtr(t+1j*k*sc/sqrt(a))/ndtr(t))
    return vv+sk+max(0.,cut-cf)**2/2

if __name__=='__main__':
    for e in [.675,.68,.69,.70,.72]:
        par=parameters(e);v,p=par[4:];d=par[1]
        b0=.001*(p/.266)**(8/3)
        best=None
        for k in (1.45,1.6,1.75,2.0,2.2):
            for factor in (.15,.4,1,2):
                b=b0*factor;cut,r,t,g=common(b,k)
                cut-=max(1e-9,abs(cut-exp(-k*k/2))*.005)
                search=[]
                for h in [d-b,d]:
                    o=minimize(lambda X:number(par,b,k,cut,(*X,h)),[v,p],method='Nelder-Mead',options={'xatol':3e-12,'fatol':2e-18})
                    search.append((o.fun,*o.x,h))
                val,*x=min(search)
                if best is None or val>best[0]:best=(val,e,b,k,cut,r,t,-g,*x)
        print(' '.join(format(a,'.14g') for a in best),flush=True)
