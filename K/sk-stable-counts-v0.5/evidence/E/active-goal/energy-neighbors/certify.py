"""Directed entropy debit and rare-profile cap for decoded weak-field neighbors."""
import csv
from pathlib import Path
from flint import arb as A,ctx
ctx.prec=130
here=Path(__file__).absolute().parent
def entropy(p): return -p*p.log()-(1-p)*(1-p).log()
def rel(x,y): return x*(x/y).log()+(1-x)*((1-x)/(1-y)).log()
def phi(z): return (-z*z/2).exp()/(2*A.pi()).sqrt()
def cdf(z): return (-z/A(2).sqrt()).erfc()/2
def spectral_f(z):return ((1+z).log()-z+z*z/2)/2
def compute(row,thermal):
    e,beta,a,b,theta,p,eta,z,u,linear=map(A,row)
    rowmass=theta*z*z+2*z*phi(z)+2*(1-z*z)*cdf(-z)+A('.0001')
    d,r=A('.0001'),A('.01')
    s=(4*(entropy(d)+d*(1+2/r).log())).sqrt()+A('.0001')
    squared=((rowmass.sqrt()+s)/(1-r))**2
    drift=16*squared*theta*p*p/(eta*a)**2
    assert 0<drift<d
    arg=(1-eta)*a/(4*(p*(1-p)*rowmass).sqrt())
    assert arg*arg>3
    fluct=A('1.0001')*theta/rowmass*cdf(-arg)
    err=drift+fluct
    assert 0<err<A('.5')
    credit=theta*(entropy(p)-2*beta*p*(b+A('2.001')*p))-entropy(err)
    normal_t=A('1.35');m=2*e
    raw=(2*cdf(normal_t)).log()+normal_t**2/2-normal_t*m+m*m/4
    rawprob=(cdf(b-normal_t)-cdf(a-normal_t))/cdf(normal_t)
    d0=2-m;g=-u*u/(2*(1+u)*d0);precision=1-2*g
    location=linear/precision;inv_sd=precision.sqrt()
    moderate=(cdf((b-location)*inv_sd)-cdf((a-location)*inv_sd))/cdf(location*inv_sd)
    angular=((2*cdf(linear/inv_sd)).log()-precision.log()/2+linear**2/(2*precision)
             +m*m/4-linear*m-g*(m*m+d0*(1+u))-spectral_f(u))
    assert 0<theta<moderate<1 and theta<rawprob<1
    rare_raw=raw-rel(theta,rawprob)
    rare_spec=max(angular-rel(theta,moderate),raw-spectral_f(A(1)))
    rare=min(rare_raw,rare_spec)
    final=max(thermal-credit,rare)
    return dict(credit=credit, rare=rare,rich=thermal-credit,upper=final,
                drift=drift, fluct=fluct,moderate=moderate,raw=raw,angular=angular)
def run():
    rows=[
      ('.760','5.24','.3562','.5436','.03735','.000344','.505','2.08','.35869255451929','1.67567610569261'),
      ('.762','7.12','.2462','.4348','.01743','.0002465','.522','2.377','.36614549445330','1.69668308938785'),
      ('.763','14.208793822','.09965','.2711','.00445','.0000801','.568','2.845','.36985977549720','1.70733107724778')]
    thermal={}
    for name in ('thermal-refine.log','deep-thermal.log'):
        for line in (here/name).read_text().splitlines():
            e,n,_,_,lo,hi=line.split()
            if int(n) in (900,1100):thermal[e]=A(hi)+A('1e-16')
    assert len(thermal)==len(rows)==3
    out=[]
    for row,(target,wrong) in zip(rows,[('.025488203879','.025482'),('.013518825446','.013515'),('.003565008272','.00356480')]):
        e=row[0];res=compute(row,thermal[e])
        assert res['upper']<A(target),(row,res)
        assert res['upper']>A(wrong)
        print(e,'prior thermal',thermal[e],'computed credit',res['credit'],'rare',res['rare'],
              'rich',res['rich'],'stability upper',res['upper'],'declared',target,flush=True)
        print('false ceiling',wrong,'excluded for the same estimator; drift error',res['drift'],
              'Bernoulli error',res['fluct'],flush=True)
        out.append(row+(target,wrong))
    with (here/'bounds.csv').open('w') as fp:
        w=csv.writer(fp);w.writerow(['energy','beta','low_field','high_field','eligible','flip_prob','bias_split','row_threshold','angular_u','angular_linear','certified_upper','rejected_estimator_cutoff']);w.writerows(out)
if __name__=='__main__':run()
