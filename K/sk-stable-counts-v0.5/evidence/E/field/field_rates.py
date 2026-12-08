"""Directed enclosures for the variance-capped annealed exponent at positive depths."""
from decimal import Decimal as D
from pathlib import Path
import csv
from interval_normal import Interval as I, _density, _normal_cdf
P = I.point
ROOT = Path(__file__).absolute().parent

def terms(t):
    phi = _normal_cdf(t)
    s = _density(t) / phi
    u = t + s
    return phi, s, u, 1 - s * u

def calculate(energy):
    e = P(energy)
    m, v = 2*e, 2-2*e
    def sign(x):
        _, _, u, central = terms(P(x))
        return central - v * (u/m).square()
    lo, hi = D('.8'), D('3.1')
    assert sign(lo).lower > 0 > sign(hi).upper
    for _ in range(62):
        mid = (hi+lo)/2
        val = sign(mid)
        if val.lower > 0:
            lo = mid
        elif val.upper < 0:
            hi = mid
        else:
            raise ArithmeticError('undecided root sign')
    t=I(lo,hi)
    cdf, s, u, _ = terms(t)
    a=(u/m).square()
    assert a.lower > 1
    S=(2*cdf).ln() - a.ln()/2 + (1-t*s-v)/2 - e.square()
    return t, a, S

def check_floor(energy, claimed_floor):
    return calculate(energy)[2].lower > D(claimed_floor)

def main():
    rows=[]
    labels={'.69':'.107', '.70':'.095', '.72':'.066', '.74':'.031'}
    for energy in ('.673','.68','.69','.70','.71','.72','.73','.74','.75','.757','.7575','.758','.76','.7632'):
        t,a,s=calculate(energy)
        rows.append((energy,t.lower,t.upper,a.lower,a.upper,s.lower,s.upper))
        if energy in labels:
            assert check_floor(energy,labels[energy])
            assert not check_floor(energy,D(labels[energy])+D('.003'))
            print(energy,'accepted floor',labels[energy],'rejected shifted floor',D(labels[energy])+D('.003'),'enclosure',s)
    assert len(rows)==14
    with (ROOT/'field-rates.csv').open('w') as f:
        writer=csv.writer(f)
        writer.writerow(('energy','t_lo','t_hi','a_lo','a_hi','S_lo','S_hi'))
        writer.writerows(rows)
    lo,hi=D('.755'),D('.757')
    assert calculate(lo)[2].lower>0>calculate(hi)[2].upper
    for _ in range(40):
        mid=(lo+hi)/2
        s=calculate(mid)[2]
        if s.lower>0: lo=mid
        elif s.upper<0: hi=mid
        else: raise ArithmeticError('undecided rate sign')
    assert calculate(lo)[2].lower>0>calculate(hi)[2].upper
    print('Zero sign bracket',lo,hi)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    main()
