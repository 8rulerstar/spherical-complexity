"""A mismatch saving for the two replicas in a positive-margin Hamming tail."""
from fractions import Fraction as F
from flint import arb as A
def rat(q):q=F(q);return A(q.numerator)/q.denominator
def calc(e,b,l0,g0,K,M,Y,J,stop,saving):
    pi=A.pi();cdf=lambda x:(-x/A(2).sqrt()).erfc()/2
    pdf=lambda x:(-x*x/2).exp()/(2*pi).sqrt()
    entropy=lambda x:-x*x.log()-(1-x)*(1-x).log()
    mx=(1-rat(stop))/2
    l,g=l0/2,g0/2
    p=J-A(2).log()+e**2/2+l0*2*e+g0*M-K*Y
    # Uniform in |z-e|<.05 and on the short positive-real integration window.
    zmax=e+A('.05');shift=A('.05')
    sigma_hi=2*mx.sqrt()
    xmax=b+3*sigma_hi
    t0=b-b-A('2.3');h=A('1.82')
    lpot=(l0*b+g0*b*b-K*(t0*t0-h)**2).exp()
    xx=b.union(xmax);xx0=xx-b-A('2.3')
    assert l0+2*g0*xx-4*K*xx0*(xx0*xx0-h)>0 and xMaxCheck(e,shift,b,xmax)
    m0=pdf(zmax-b)*lpot/(p+e*shift).exp()
    vals=[]
    for j in range(80):
        al=j*mx/80;au=(j+1)*mx/80;aa=al.union(au);u=2*aa
        assert b*(1-4*g*u)-2*u*l>0
        minor=-b*b*(1-4*g*u)/4+u*b*l-u*((1-2*g*u)*(1-2*g*(2-u))).log()/4
        raw=-J+entropy(au)-aa*p+minor
        outer=raw+e*aa*shift-shift*shift/2
        inner=raw+e*e*aa*aa/2
        if saving:
            # P(Y<b | X=x), where x=b+t*sigma and 0<=t<=3.
            # r=(1-2alpha), sigma=2 sqrt(alpha(1-alpha)).
            sh=(zmax-b)*(au/(1-au)).sqrt()
            quad=sum(cdf(-A(i)/64-sh) for i in range(1,193))/64
            sigma_lo=2*(al*(1-au)).sqrt()
            inner-=(1-au)*sigma_lo*m0*quad
        vals.append((inner.upper().max(outer.upper())))
    return max(vals,key=float)
def xMaxCheck(e,shift,b,xmax):return xmax<e-shift and b<e-shift
if __name__=='__main__':
    from translations import make
    for idx in ('3','4'):
        cfg,_=make(idx,'right');l,g,k,M,v,Y,J=cfg['parameters'](False);e=A(cfg['e']);b=A(cfg['b'])
        for q in ['.9995','.9997']:
            for save in [False,True]:print(idx,q,save,calc(e,b,l,g,k,M,Y,J,q,save))
