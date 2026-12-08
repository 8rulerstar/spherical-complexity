"""Re-tune the angular rich/deficient split after changing the scalar pressure."""
from math import log,log1p,exp,sqrt,pi
from scipy.special import ndtr,ndtri
from scipy.optimize import differential_evolution
import numpy as np
from trials import D
def entropy(z):return -z*log(z)-(1-z)*log1p(-z) if 0<z<1 else 0
def rel(q,p):return q*log(q/p)+(1-q)*log((1-q)/(1-p))
def search(e,B,scalar):
    m=2*e;d0=2-m
    u,l={.76:(.35869255451929,1.67567610569261),.762:(.36614549445330,1.69668308938785)}[e]
    g=-u*u/(2*(1+u)*d0);prec=1-2*g;z=l/sqrt(prec)
    t=1.35;r0=log(2*ndtr(t))+t*t/2-t*m+m*m/4
    ang=log(2*ndtr(z))-log(prec)/2+l*l/(2*prec)+m*m/4-l*m-g*(m*m+d0*(1+u))-(log1p(u)-u+u*u/2)/2
    s=2*sqrt(entropy(.0001)+.0001*log(201))+.0001
    def lower(params,verbose=False):
        a,b,th,lp,eta=params;p=exp(lp)
        if b<a:return -.5
        rp=(ndtr(b-t)-ndtr(a-t))/ndtr(t);sp=(ndtr((b-l/prec)*sqrt(prec))-ndtr((a-l/prec)*sqrt(prec)))/ndtr(z)
        if th>=min(rp,sp):return -.2
        rare=min(r0-rel(th,rp),ang-rel(th,sp));zt=ndtri(1-th/2)
        row=th+2*zt*exp(-zt*zt/2)/sqrt(2*pi)+.0001
        chi=((sqrt(row)+s)/.99)**2
        drift=16*chi*th*p*p/(eta*a)**2
        if drift>=.0001:return -.1
        arg=(1-eta)*a/(4*sqrt(p*(1-p)*row))
        if arg*arg<3:return -.1
        err=drift+1.0001*th/row*ndtr(-arg)
        gain=th*(entropy(p)-2*B*p*(b+2.001*p))-entropy(err)
        if verbose:return zt,p,gain,rare
        return min(gain,scalar-rare)
    out=differential_evolution(lambda x:-lower(x),[(.08,1.1),(.3,1.3),(.005,.10),(-20,-6),(.09,.9)],seed=81,tol=2e-6,popsize=14,maxiter=240)
    print(e,B,scalar-[lower(out.x)][0],out.x,lower(out.x,True),flush=True)
if __name__=='__main__':
    search(.76,5.30544,.0252800794);search(.762,7.41726,.0130119304)
