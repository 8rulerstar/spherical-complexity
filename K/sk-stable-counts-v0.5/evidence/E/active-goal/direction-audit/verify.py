"""Outward scalar bounds for the conditional cosine argument at depth .75."""
from decimal import Decimal as D
from pathlib import Path
import csv
import re
import sys

HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parents[1]/'field'))
from interval_normal import Interval as I, PI
P=I.point


def ball(txt):
    m=re.fullmatch(r'\[([-\d.e+]+) \+/- ([-\d.e+]+)\]',txt)
    assert m
    center,radius=map(D,m.groups())
    return I(center-radius,center+radius)


def magnitude(x):
    return P(x.magnitude())


def test(band, allowance):
    with (HERE.parent/'directions'/'coordinates.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if D(r['energy'])==D('.75'))
    v0,p0,c0,chi=map(ball,[row[k] for k in ('optimal_variance','mass_at_two',
                                           'residual_variance','cosine_minus_normal')])
    assert chi.upper<D('-.03365')
    m=P('1.5'); d=P('.5'); h=P('.00001')
    v=I(v0.lower-h.upper,v0.upper+h.upper)
    r=m-v/d
    pr=1-d/(1-r)
    invpoly=d/(1-magnitude(r)).square()
    # Oscillation bound chosen conservatively for total variation.
    weight_off=2*invpoly/band*allowance.sqrt()
    regular=2/PI*invpoly*band.sqrt()
    p=I(pr.lower-weight_off.upper, pr.upper+weight_off.upper+regular.upper)
    db=I(d.lower-band.upper,d.upper)
    c=1-p*(1+db.square()/v)
    hcoef=p.sqrt()*db/v-p0.sqrt()*d/v0
    shift=2*(magnitude(p.sqrt()-p0.sqrt())+magnitude(hcoef)*v.sqrt())
    error=2*magnitude(c-c0)+shift
    # A 1e-5 variance change forces a Bregman gap.
    u0=v0/d-1
    useg=I(u0.lower-(h/d).upper,u0.upper+(h/d).upper)
    curvature=(1-1/(1+useg).square())/2
    gap=curvature*(h/d).square()/2
    # The sphere net uses radius .0005 and a dimension upper from the bulk.
    bandmass=2/(3*PI)*band*band.sqrt()
    net=bandmass*P(4001).ln()
    # A projected chi-square norm may use this Chernoff threshold at large n.
    norm_h=P('.0005')
    chi_rates=[]
    for a in [ (1-norm_h).square(),(1+norm_h).square() ]:
        chi_rates.append((a-1-a.ln())/2)
    sphere=min(min(x.lower for x in chi_rates),D('0.000001')/2)
    residual=min(sphere,D('0.00000025')/2)
    print('band',band,'entropy allowance',allowance,'p range',p,'cosine error',error)
    print('variance loss',gap,'uniform net overhead',net,'point chi rate',sphere,
          'projected rate',residual)
    return (p.lower>D(0) and p.upper<D(1) and c.lower>=0 and c.upper<=1
            and error.upper+D('.004')+D('.003')+D('.003')< -chi.upper
            and net.upper+D('1e-8')<sphere and residual>D('1e-8')
            and gap.lower>D('1e-11'))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    assert test(P('1e-6'),P('1e-18'))
    print('finite-band comparison at entropy allowance 1e-18 PASS')
    assert not test(P('1e-6'),P('1e-15'))
    print('same finite-band comparison at inflated allowance 1e-15 FAIL')
