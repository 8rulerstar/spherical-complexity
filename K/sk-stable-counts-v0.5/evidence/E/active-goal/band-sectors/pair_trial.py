"""Directed upper on common-sector, high-overlap, two-profile expectation at .75."""
from sector_trial import A,p,m,d,v,I,a,norm,cdf,two
from math import ceil
from scipy.special import roots_hermitenorm,logsumexp,roots_legendre
import numpy as np
LAMBDA=[A(x) for x in ('0','.005','.014','.025','.05','.1','.15','.24','.31','.4','.52','.66','.85','1.1','1.45','2','2.7','4.2','6','8')]
tests=[tuple(map(A,row.split())) for row in ('1.0867 0','1.018 .089','.944 .196','.879 .302','.822 .409',
            '.772 .521','.727 .64','.686 .771','.650 .923','.618 1.110','.588 1.369','.561 1.838')]
r=m-v/d
def oriented_intercept(al,ga,parts=1536):
    T=A(10);w=T/parts;t=A(0);slope=2*abs(al);sc=slope*slope
    for i in range(parts):
        left=i*w;right=left+w;mid=left+w/2
        value=((2*al*mid).cosh()*2*ga.exp()+2*(-ga).exp()).log()
        val=abs(ga)+2*two+slope*right
        deriv=norm(left)*((1+right*right)*val+2*right*slope+sc)
        t+=2*(w*norm(mid)*value+A(0,(w**3*deriv/24).upper()))
    tail=2*((abs(ga)+2*two)*cdf(-T)+slope*norm(T))
    return t+A(0,tail.upper())-2*al*a
def delta(x):
    y=2*x/(1+(1+4*x*x).sqrt())
    return x*(1-y)-(1-y*y).log()/2
def compare(n=2048):
    step=A.pi()/n
    # lambda=2 cos(theta), g0 decreases with theta.
    z0=A(0);tt=A(0)
    vals=[A(0) for l in LAMBDA]
    high=[A(0) for l in LAMBDA];rawmax=2*d/(A.pi()*(1-p)*(1-r)**2);old=None
    for i in range(n):
        th=(i+1)*step;z=(th-(2*th).sin()/2)/A.pi()
        mass=z-z0;lam=2*th.cos()
        gg=d/((1-p)*(2-lam)*(1+r*r-r*lam))
        assert gg>0 and mass>0
        for j,t in enumerate(LAMBDA):
            vals[j]+=(mass*delta(t*gg)).lower()
            high[j]+=(t*rawmax*th if old is None else mass*delta(t*old)).upper()
        old=gg
        z0=z
    theta=[oriented_intercept(al,ga) for al,ga in tests]
    def bound(ql,qu):
        cl=(ql-p)/(1-p);ch=(qu-p)/(1-p)
        assert cl>0 and ch<1
        ent=min((h-ga*(qu if ga<0 else ql)).upper() for h,(al,ga) in zip(theta,tests))
        orient=min((l*(1-cl)-debit).upper() for l,debit in zip(LAMBDA,vals))
        return (ent-2*I-(1-ch*ch).log()/2+orient).upper()
    top=-1.;peak=0;count=0
    for j in range(826,1900):
        ql,qu=A(j)/2000,A(j+1)/2000
        val=float(bound(ql,qu));count+=1
        if val>top:top=val;peak=j
    tail=A('.03969')-A('.025')*A('.025').log()-A('.975')*A('.975').log()
    assert count==1074 and top<.21 and tail<A('.16')
    print('q .413 to .950',count,'overlap cells, largest upper',top,'box',peak/2000,(peak+1)/2000)
    print('q .95 to 1, one anchored spin times Hamming cap',tail)
    # Independently compute this same discrete dual trial MENU, at the point of largest certified tile upper.
    x,w=roots_legendre(900);t=(1+x)*np.pi/2;wg=w*np.sin(t)**2
    lam=2*np.cos(t);pp,dd,rr=map(float,(p,d,r));g=dd/((1-pp)*(2-lam)*(1+rr*rr-rr*lam))
    gl,wl=roots_hermitenorm(200);wl/=np.sqrt(2*np.pi);qh=(peak+.5)/2000;cc=(qh-pp)/(1-pp)
    result=[]
    for al,ga in tests:
        al=float(al);ga=float(ga)
        scr=np.array([ga+2*al*gl,ga-2*al*gl,np.zeros_like(gl)-ga+np.log(2)])
        result.append(wl@logsumexp(scr,axis=0)-2*al*np.sqrt(pp)-ga*qh)
    ang=[]
    for x in LAMBDA:
        l=float(x);gg=l*g;y=2*gg/(1+np.sqrt(1+4*gg**2))
        ang.append(l*(1-cc)-wg@(gg*(1-y)-np.log1p(-y*y)/2))
    real=min(result)+min(ang)-2*float(I)-np.log1p(-cc*cc)/2
    print('separate Gaussian/semicircle quadrature at that mid point',real)
    assert 0<top-real<.0025
    # Wrong global cap .20 fails the actual upper-checking procedure on the worst cell.
    witness=bound(A(peak)/2000,A(peak+1)/2000)
    point=(A(peak)+A('.5'))/2000;cc=(point-p)/(1-p)
    certlo=min((h-ga*point).lower() for h,(al,ga) in zip(theta,tests))
    certlo+=min((l*(1-cc)-hi).lower() for l,hi in zip(LAMBDA,high))
    certlo=certlo-2*I-(1-cc*cc).log()/2
    assert witness>A('.20') and certlo>A('.20')
    print('same dual menu rejects .20; pointwise lower and tile upper',certlo.lower(),witness)
if __name__=='__main__':compare()
