"""Directed primal and dual enclosures for the angular-test bound."""
from decimal import Decimal as D
from pathlib import Path
import csv
import sys

HERE=Path(__file__).absolute().parent
E=HERE.parents[1]
sys.path.insert(0,str(E/'field'))
from interval_normal import Interval as I, _normal_cdf, _density
P=I.point


def root_increasing(fn, left, right):
    lo,hi=D(left),D(right)
    assert fn(P(lo)).upper<0<fn(P(hi)).lower
    for _ in range(82):
        x=(lo+hi)/2
        val=fn(P(x))
        if val.lower>0: hi=x
        elif val.upper<0: lo=x
        else: break
    return I(lo,hi)


def free(t):
    mills=_density(t)/_normal_cdf(t)
    mean=t+mills
    return mean, 1-mills*mean, mills


def cost(u):
    assert u.lower>=0 and u.upper<=1
    return ((1+u).ln()-u+u.square()/2)/2


def raw_rate(m,p,a,v):
    g=(1-a)/2
    return ((2*_normal_cdf(p/a.sqrt())).ln()-a.ln()/2+p.square()/(2*a)
            +m.square()/4-p*m-g*(m.square()+v))


def check_row(rec):
    e=P(rec['energy'])
    u=P(rec['u'])
    m=2*e
    k=2-m
    v_ref=k*(1+u)
    a=1+u.square()/((1+u)*k)
    # Any rational linear tilt gives the supporting-plane upper bound.
    fixed_p=P(rec['linear'])
    tangent=raw_rate(m,fixed_p,a,v_ref)-cost(u)
    base_t=root_increasing(lambda t:free(t)[0]-m,0,3)
    anneal=raw_rate(m,base_t,P(1),P(0))
    assert (anneal-cost(P(1))).upper<tangent.lower
    # Tilt at this same precision but with its exact mean enforced.
    target=m*a.sqrt()
    t=root_increasing(lambda t:free(t)[0]-target,0,3)
    v=free(t)[1]/a
    u_law=v/k-1
    lower=raw_rate(m,t*a.sqrt(),a,v)-cost(u_law)
    assert tangent.upper-lower.lower < D('8e-22')
    computed=D(rec['upper'])
    assert lower.lower-D('3e-14')<computed<tangent.upper+D('3e-14')
    deficit=anneal-tangent
    assert deficit.lower>0
    return tangent,lower,anneal,deficit


def interval_check(expr,threshold,relation):
    cut=D(threshold)
    if relation=='<':
        if expr.upper < cut: return True
        if expr.lower > cut: return False
    elif relation=='>':
        if expr.lower > cut: return True
        if expr.upper < cut: return False
    raise ArithmeticError('Undecided comparison')


def main():
    critical=root_increasing(lambda t:sum(free(t)[:2])-2,1,'1.2')
    m,v,s=free(critical)
    dprime=2+2*s*(m.square()-v)/v
    cubic=(dprime/v).positive_integer_power(3)/6
    second=1+critical*m
    third=critical*second+2*m
    fourth=critical*third+3*second
    kappa=fourth-second.square()-(third-m*second).square()/v
    quadratic=dprime.square()/(2*kappa)
    print('critical depth',m/2,'cubic coefficient',cubic,'hard-cap quadratic coefficient',quadratic)
    assert interval_check(cubic,'14.40609','>')
    assert not interval_check(cubic,'14.40610','>')
    print('cubic > 14.40609 PASS; cubic > 14.40610 FAIL from interval endpoints')
    with (HERE/'replay.csv').open() as f:
        inputs=list(csv.DictReader(f))
    assert len(inputs)==11 and len({r['energy'] for r in inputs})==11
    with (HERE/'bounds.csv').open('w') as f:
        writer=csv.writer(f)
        writer.writerow(('energy','functional_lo','functional_hi','annealed_lo','annealed_hi',
                         'deficit_lo','deficit_hi'))
        for rec in inputs:
            outer,inner,annealed,deficit=check_row(rec)
            writer.writerow((rec['energy'],inner.lower,outer.upper,annealed.lower,
                             annealed.upper,deficit.lower,(annealed-inner).upper))
            print(rec['energy'],'functional interval',inner.lower,outer.upper)
            if rec['energy']=='0.75':
                enclosure=I(inner.lower,outer.upper)
                assert interval_check(enclosure,'.042003','<')
                assert not interval_check(enclosure,'.042002','<')
                print('same upper functional < .042003 PASS; < .042002 FAIL')
    assert interval_check(cost(P('.3')),'0.00368','>')
    assert not interval_check(cost(P('.3')),'0.00369','>')
    print('angular cost at .3 > .00368 PASS; > .00369 FAIL')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    main()
