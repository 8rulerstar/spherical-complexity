"""Outward enclosures for a marked angular sector at fixed profile."""
from pathlib import Path
import sys
from flint import arb as R, acb as C, ctx

DIR=Path(__file__).resolve().parent
sys.path.insert(0,str(DIR.parent/'directions'))
from verify import parameters, cdf, increasing_root
ctx.prec=150

def integrate(fn):
    result=C(0)
    for i in range(10):
        result+=C.integral(fn,i,i+1,rel_tol=1e-24,abs_tol=1e-26)
    assert result.imag.contains(0)
    return result.real

TRIALS={'.72':('.59808306','-.21110477','.12280158','-.27045056'),
        '.75':('.93875043','-.18589923','.12208688','-.19655327')}

def run(depth):
    m,d,u,alpha,t,v,p,_=parameters(R(depth))
    a=p.sqrt(); r=m-v/d
    I=(1+r*r)/4-d.log()/2
    I0=I+(-p).log1p()/2
    m0=(m-2*p)/(1-p)
    v0=(m*m+v-4*p)/(1-p)-m0*m0
    K=(2-m0)*a; B=((1-p)*v0).sqrt()
    l,eta,zeta,lc=map(R,TRIALS[depth]); c=lc.exp(); rt=c.sqrt()
    h0=m0*rt/B+eta/rt; slope=K*rt/B+zeta/rt
    assert l>0 and h0>0 and slope>0 and R('.5')<c<1 and abs(l)<1 and abs(zeta)<R('.15') and abs(eta)<R('.3')
    # Positive branch alone gives log S >= -log(2) for z >= 0.
    # Each branch is bounded above by exp(C*(1+z²)), C=3 via the checked coefficients.
    mu0=(2/R.pi()).sqrt()
    def tw(x):return (-(x*x)/2).exp()*mu0
    def site(z):
        b=eta+zeta*z
        return (l*z + b*b/(2*c)-lc/2).exp()*cdf(h0+slope*z)
    def density(j):
        def fn(z,flag):
            f=site(z);g=site(-z);h=f+g
            if j==0: return tw(z)*h.log(analytic=flag)
            mag=(f-g)/h
            if j==1:return tw(z)*z*mag
            return tw(z)*mag**2
        return fn
    T=R(10); tail=2*cdf(-T); tm=mu0*(-T*T/2).exp(); t2=tail+T*tm
    glob=integrate(density(0))+R(0,(3*(tail+t2)).upper())
    corr=integrate(density(1))+R(0,tm.upper())
    qq=integrate(density(2))+R(0,tail.upper())
    A0=-I0-l*a+(c-1)/2+glob
    variance=qq-corr*corr
    slope0=increasing_root(lambda t:t*(2*cdf(1/t)-1)-a,'.01',8)
    cutoff=1/slope0
    Q=slope0**2*(2*cdf(cutoff)-1-cutoff*mu0*(-cutoff**2/2).exp())+2*cdf(-cutoff)
    assert variance>0 and qq>Q>p and max(corr.rad(),A0.rad(),qq.rad())<R('1e-16')
    deficit=R('.00001')
    mandatory=p+(variance.sqrt()-(2*deficit).sqrt())**2
    assert variance>2*deficit and mandatory>Q
    threshold=(variance.sqrt()-(Q-p).sqrt())**2/2
    sharp=A0-threshold
    U=(2*cdf(t)).log()-alpha.log()/2+(1-t*(m*alpha.sqrt()-t)-v)/2-(m/2)**2 - ((1+u).log()-u+u*u/2)/2
    print(depth,'A',A0,'a',a,'p',p,'base direction optimum U',U,'U-A',U-A0,'m template corr',corr,'q template',qq,'V',variance,'Q',Q,'threshold',threshold,'U geometry-bound sector at q=Q',sharp,'forced q at A−1e−5',mandatory,flush=True)
    if depth=='.72':
        assert U-A0>R('.0002696') and not U-A0>R('.0002698') and U-A0<R('.0002698')
        assert mandatory>R('.2744') and mandatory<R('.2745')
        print('the same sector-pair lower estimator rejects .2745 and exceeds .2744',flush=True)
    return A0,corr,qq,Q,threshold,mandatory
if __name__=='__main__':
    for d in TRIALS:run(d)
