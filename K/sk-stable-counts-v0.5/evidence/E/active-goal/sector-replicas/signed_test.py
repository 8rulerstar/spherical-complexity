"""Finite-depth probes of the odd Hermite signal after cap smoothing."""
from pathlib import Path
import sys
import mpmath as mp
from flint import arb as A, acb as B, ctx

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'directions'))
from verify import parameters,cdf
ctx.prec=180;mp.mp.dps=52
z0=A('.67213297588087786486107978')
rho=A('.91')
coef3=3*(-A(1)/2).exp()
# k3 from the directed critical recurrence, bracket widened outwards.
k3=A('-1.70514822002046214118').union(A('-1.70514822002046214115'))
limit=rho**3*k3*coef3/6

def directed(delta):
    m,d,u,a,t,v,p,c2=parameters(z0+A(delta));c=(A(3)/2).exp()/2
    slope=d/v; loc=1+slope*(t/a.sqrt()-m)
    def sin(k):
        h=k*rho*p.sqrt()*slope/a.sqrt()
        damp=-A(k*k)/2*(1-rho**2+rho**2*c2)-h*h/2
        return (B(damp,k*rho*p.sqrt()*loc).exp()*cdf(B(t,h))/cdf(t)).imag
    sig=sin(1)-c*sin(2)
    return sig/p**(A(3)/2)

def hand(delta):
    rho=mp.mpf('.91');m=2*(mp.mpf('.67213297588087786486107978')+mp.mpf(delta));d=2-m
    def equations(t,u):
        a=1+u**2/(d*(1+u));ell=mp.npdf(t)/mp.ncdf(t)
        return (t+ell)/mp.sqrt(a)-m,(1-ell*(t+ell))/a-d*(1+u)
    t,u=mp.findroot(equations,(mp.mpf('1.09'),mp.mpf('.0001')))
    v=d*(1+u);a=1+u**2/v;p=u/(u+d);c=mp.exp(mp.mpf('1.5'))/2
    c2=1-p*(1+d*d/v)
    def s(z):
        h=(z+t)/mp.sqrt(a);w=1+d*(h-m)/v;am=rho*mp.sqrt(p)*w
        var=1-rho*rho+rho*rho*c2
        return mp.npdf(z)/mp.ncdf(t)*(mp.exp(-var/2)*mp.sin(am)-c*mp.exp(-2*var)*mp.sin(2*am))
    return mp.quad(s,[-t,1,4,mp.inf])/p**mp.mpf('1.5')

if __name__=='__main__':
    print('predicted signed test / p^(3/2)',limit)
    prev=A(1)
    for delta in ('.0001','.00001','.000001'):
        obs=directed(delta);alt=hand(delta);err=abs(obs-limit)
        assert obs.contains(A(mp.nstr(alt,47))) and err<prev/5
        prev=err
        print('delta',delta,'outward ratio',obs,'half-line',mp.nstr(alt,24),'error',err)
    assert prev<A('.00001')
    # Incorrect statistic omits the cap smoothing. Check this distinguishably fails.
    assert abs(obs-k3*coef3/6)>A('.1')
    print('dropping the cap smoothing changes the predicted ratio by more than .1')
