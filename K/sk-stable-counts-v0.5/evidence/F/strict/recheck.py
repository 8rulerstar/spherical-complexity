"""Independent real-Arb enclosure via truncated-normal moments and cosine polynomials."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
import csv
import sys

from flint import arb as B, ctx

ctx.prec=128
BASE=Path(__file__).resolve().parent


def pt(q):
    return B(q.numerator)/q.denominator


def segment(l,r):
    return pt(l).union(pt(r))


def cdf(x):
    return (1+(x/B(2).sqrt()).erf())/2


def solve(depth):
    m=2*B(depth)
    d=2-m
    def evaluate(u):
        v=d*(1+u)
        a=1+u*u/v
        lam=(1-a*v)/(m*a.sqrt())
        t=m*a.sqrt()-lam
        return lam*cdf(t)-(-t*t/2).exp()/(2*B.pi()).sqrt(),a,t,v,lam
    l,r=B(0),B(1)
    assert evaluate(l)[0]>0>evaluate(r)[0]
    for _ in range(95):
        mid=(l+r)/2
        residual=evaluate(mid)[0]
        if residual>0:
            l=mid
        else:
            assert residual<0
            r=mid
    _,a,t,v,lam=evaluate(l.union(r))
    return m,d,a,t,v,lam


def polynomial(v,h,m,a,t,mills,k):
    # W=1+h(H-m)/v. Evaluate its 24-degree Taylor upper on cos(k*sqrt(p)*W).
    # The recurrence is integration by parts for the cut normal at lower endpoint L.
    A=1+h*(t/a.sqrt()-m)/v
    sd=h/(v*a.sqrt())
    L=1-h*m/v
    one=B(1)
    cmom=[one,A+sd*mills]
    lp=one
    coeff=[one]
    for j in range(2,25):
        lp*=L
        cmom.append(A*cmom[-1]+(j-1)*sd*sd*cmom[-2]+sd*mills*lp)
        if j%2==0:
            coeff.append((-1)**(j//2)*k**j*cmom[-1]/factorial(j))
    return coeff


def poly_cf_upper(coeff,p,remaining,k):
    value=coeff[-1]
    for c in reversed(coeff[:-1]):
        value=value*p+c
    return value*(-k*k*remaining.max(0)/2).exp()


def ferr(d,v,vs):
    def f(z):
        return ((z+1).log()-z+z*z/2)/2
    u=vs/d-1
    def gap(w):
        z=w/d-1
        return f(z)-f(u)-(z-u)*u*u/(2*(1+u))
    # Outside the star, the supporting-line gap is monotone on either side.
    if v<vs:return gap(v.upper()).max(0)
    if v>vs:return gap(v.lower()).max(0)
    return B(0)


def spectral(m,d,v,p,b):
    r=m-v/d
    assert 0<r<1
    norm=(1-r)**2
    atom=(1-r-d)/(1-r)
    rk=d*(4-b).sqrt()*b.sqrt()/((norm+r*b)*B.pi())
    a=b*norm/d
    loss=(a*(atom+rk-p)+a*a*(1-p)**2/2-2*(1+2*B(2).log())*b*b.sqrt()/(3*B.pi()))/2
    return loss.max(0)


def check(row):
    m,d,a,t,vs,lam=solve(row['energy'])
    b,k,cut,goal=[B(row[z]) for z in ('band','frequency','cut','decrement')]
    lo,hi=Q(row['vlo']),Q(row['vhi'])
    assert ferr(d,pt(lo),vs)>goal and ferr(d,pt(hi),vs)>goal
    # Closed bins for the complete band mean, coalesced in exponential tilts by monotonicity bounds.
    parts=8 if row['energy']=='.72' else 1
    hs=[(d-b*j/parts).union(d-b*(j+1)/parts) for j in range(parts)]

    @lru_cache(maxsize=12000)
    def data(vl,vr):
        v=segment(vl,vr)
        return [(polynomial(v,h,m,a,t,lam,k),1+h*h/v) for h in hs]

    vol=Q(0);leaves=nodes=0
    stack=[(lo,hi,Q(0),Q(1))]
    while stack:
        vl,vr,pl,pr=stack.pop()
        nodes+=1
        assert nodes<2400000
        v=segment(vl,vr);p=segment(pl,pr)
        val=ferr(d,v,vs)+spectral(m,d,v,p,b)
        if val>goal or p*(1+(d-b)**2/v)>1:
            good=True
        else:
            good=True
            for coeff,sh in data(vl,vr):
                rem=1-p*sh
                if rem<0:
                    continue
                if not val+(cut-poly_cf_upper(coeff,p,rem,k)).max(0)**2/2>goal:
                    good=False
                    break
        if good:
            vol+=(vr-vl)*(pr-pl);leaves+=1
        elif (vr-vl)*3>(pr-pl):
            mid=(vl+vr)/2
            stack.extend([(vl,mid,pl,pr),(mid,vr,pl,pr)])
        else:
            mid=(pl+pr)/2
            stack.extend([(vl,vr,pl,mid),(vl,vr,mid,pr)])
        assert good or max(vr-vl,pr-pl)>Q(1,10**13),(vl,vr,pl,pr)
    assert vol==hi-lo and nodes==2*leaves-1
    expected={".675":19131,".68":10431,".69":4667,".70":3417,".72":3181}
    assert leaves==expected[row['energy']]
    # The Taylor partial sum of index 11 bounds cos from below globally;
    # the index-12 partial sum bounds it from above. Reverse signs when
    # forming the upper on the loss to reject a stronger proposed cap.
    v,p=B(row['v_witness']),B(row['p_witness'])
    coeff=polynomial(v,d,m,a,t,lam,k)
    rem=1-p*(1+d*d/v)
    cf_lo=poly_cf_upper(coeff[:-1],p,rem,k)
    cf_hi=poly_cf_upper(coeff,p,rem,k)
    assert cf_lo<cf_hi
    u,z=vs/d-1,v/d-1
    primitive=lambda w:(w.log1p()-w+w*w/2)/2
    tangent=primitive(z)-primitive(u)-(z-u)*u*u/(2*(1+u))
    feasible=tangent+spectral(m,d,v,p,b)+(cut-cf_hi.union(cf_lo)).max(0)**2/2
    assert feasible>goal and feasible<B(row['wrong_cap'])
    print(row['energy'],'shifted loss estimate',row['wrong_cap'],'excluded by',feasible,flush=True)
    print(row['energy'],'polynomial cover',leaves,'leaves',nodes,'nodes','area',vol,'v*',vs,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    for row in csv.DictReader((BASE/'parameters.csv').open()):
        if len(sys.argv)==1 or row['energy'] in sys.argv[1:]:
            check(row)
