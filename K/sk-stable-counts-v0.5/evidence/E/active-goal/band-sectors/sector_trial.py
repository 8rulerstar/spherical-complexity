"""Directed normal quadrature for the .75 fixed-profile sector and cube capacity."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import log_ndtr
from flint import arb as A,ctx
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'directions'))
from verify import parameters,cdf
ctx.prec=110
m,d,u,k,location,v,p,res=parameters(A('.75'))
a=p.sqrt();m0=(m-2*p)/(1-p);v0=(m*m+v-4*p)/(1-p)-m0*m0
I=(1+(m-v/d)**2)/4-d.log()/2+((1-p).log())/2
K=(2-m0)*a;B=((1-p)*v0).sqrt()
al,eta,zeta,lc=map(A,['.93875','-.1859','.122087','-.196553'])
c=lc.exp();rt=c.sqrt()
M=m0*rt/B+eta/rt;S=K*rt/B+zeta/rt
bta=A('1.0867');assert 0<M and S>0 and al>0 and 0<c<1
sqrt2pi=(2*A.pi()).sqrt();two=A(2).log()
def norm(x):return (-x*x/2).exp()/sqrt2pi
def ev(z):
    def score(x):return al*x+(eta+zeta*x)**2/(2*c)-lc/2+cdf(M+S*x).log()
    l=score(z);r=score(-z)
    return l+(r-l).exp().log1p()
def cube(z):return ((bta*z).cosh()*2).log()
def envelope(x):
    # Global |site logsum| bound at |y|=x; the "+" term gives F(y)>-log(2).
    return two+al*x+(abs(eta)+abs(zeta)*x)**2/(2*c)+abs(lc)/2
def derv(x):
    der=abs(al)+abs(zeta)*(abs(eta)+abs(zeta)*x)/c+abs(S)*(1+abs(M)+abs(S)*x)
    return der, (zeta*zeta/c+S*S)+der*der
def main():
    endpoint=A(10);parts=4096;h=endpoint/parts;total=A(0);cp=A(0)
    for j in range(parts):
        l=j*h;r=(j+1)*h;x=(j+A('.5'))*h
        g=norm(x);gmax=norm(l);f=ev(x);fprime,fsecond=derv(r)
        sig=gmax*((1+r*r)*envelope(r)+2*r*fprime+fsecond)
        total+=2*(h*g*f+A(0,(h**3*sig/24).upper()))
        sig=gmax*((1+r*r)*(two+bta*r)+2*r*bta+bta*bta)
        cp+=2*(h*g*cube(x)+A(0,(h**3*sig/24).upper()))
    # Whole-line tail bounded by a weighted sum of the Gaussian moments of orders 0..2.
    Q=cdf(-endpoint);g=norm(endpoint);Z2=endpoint*g+Q
    err=2*((two+eta*eta/(2*c)+abs(lc)/2)*Q+(al+abs(eta*zeta)/c)*g+zeta*zeta/(2*c)*Z2)
    total+=A(0,err.upper());cp+=A(0,(2*(two*Q+bta*g)).upper())
    U=total-I-al*a+(c-1)/2;C=cp-bta*a
    assert U<A('.03970') and U>A('.03967')
    assert C<A('.44164') and C>A('.44162') and parts==4096
    print('sector rate',U,'cube sector capacity',C,'pair expectation upper',(U+C).upper(),'typical squared upper',(2*U).upper())
    print('same directed trial rejects caps .03967 and .44162')
    # Quadrature with independent real log-CDF and adaptive error control.
    a0,B0,K0,mr=map(float,[a,B,K,m0]);aln,en,zn,lnc=map(float,[al,eta,zeta,lc]);cn=np.exp(lnc);sc=np.sqrt(cn)
    def raw(z):
        y=np.array([z,-z]);w=en+zn*y
        return np.logaddexp.reduce(aln*y+w*w/(2*cn)-lnc/2+log_ndtr((mr+K0*y)*sc/B0+w/sc))
    g=lambda z:np.exp(-z*z/2)/np.sqrt(2*np.pi)
    uval=2*quad(lambda z:g(z)*raw(z),0,12,epsabs=2e-14)[0]-float(I)-aln*a0+(cn-1)/2
    cval=2*quad(lambda z:g(z)*np.logaddexp(float(bta)*z,-float(bta)*z),0,12,epsabs=2e-14)[0]-float(bta)*a0
    assert U.contains(A(float(uval))) and C.contains(A(float(cval)))
    print('separate real Gaussian integration',uval,cval)
if __name__=='__main__':main()
