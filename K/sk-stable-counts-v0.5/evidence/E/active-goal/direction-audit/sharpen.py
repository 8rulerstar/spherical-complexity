"""Outward reverse-entropy, variance-slab and direction tolerance comparisons."""
import csv
from decimal import Decimal as D
from verify import HERE,I,P,PI,ball,magnitude


def calc(band,theta,threshold):
    with (HERE.parent/'directions'/'coordinates.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if D(r['energy'])==D('.75'))
    v0,p0,c0,chi=map(ball,[row[k] for k in ('optimal_variance','mass_at_two',
                                             'residual_variance','cosine_minus_normal')])
    h=P('.0002');m=P('1.5');d=P('.5');v=I(v0.lower-h.upper,v0.upper+h.upper)
    r=m-v/d;pr=1-d/(1-r);A=d/(1-magnitude(r)).square()
    eps=P('.0018')
    V=2*A.square()/(PI*band.sqrt())
    fraction=theta*A/band
    eta=(theta*eps-theta.square()*V)/2
    regular=2/PI*A*band.sqrt()
    p=I(pr.lower-eps.upper,pr.upper+eps.upper+regular.upper)
    db=I(d.lower-band.upper,d.upper)
    c=1-p*(1+db.square()/v)
    coef=p.sqrt()*db/v-p0.sqrt()*d/v0
    err=2*magnitude(c-c0)+2*(magnitude(p.sqrt()-p0.sqrt())+magnitude(coef)*v.sqrt())
    net=2/(3*PI)*band*band.sqrt()*P(4001).ln()
    u=v0/d-1-h/d
    outer=(1-1/(1+u).square())*(h/d).square()/4
    print('spectral extra',eta.lower,eta.upper,'cosine drift upper',err.upper,'entropy perturbation sup',
          fraction.upper,'net upper',net.upper,'variance loss lower',outer.lower)
    assert fraction.upper<D('.5') and err.upper+D('.010')< -chi.upper
    assert outer.lower>D('1.6e-8') and net.upper<D('1.03e-7')
    return eta.lower>D(threshold)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    b=P('.000015');theta=P('.000009')
    assert calc(b,theta,'4.4e-9')
    assert not calc(b,theta,'4.5e-9')
    print('same reverse-entropy certificate exceeding 4.4e-9 PASS; exceeding 4.5e-9 FAIL')
    with (HERE.parent/'spectral'/'bounds.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if D(r['energy'])==D('.75'))
    upper=D(row['functional_hi'])-D('4e-9')
    assert upper<D('.042002490586930')
    print('energy .75 certified_decrement 0.000000004 certified_upper',upper)
