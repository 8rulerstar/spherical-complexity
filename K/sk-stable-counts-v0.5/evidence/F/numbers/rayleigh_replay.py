"""Numeric replay in physical row units, independent quadratic entropy expansion."""
import csv
from pathlib import Path

import mpmath as mp

from independent import integral_rate, raw, solve

HERE = Path(__file__).absolute().parent
mp.mp.dps = 62


def curvature(m, v, a):
    # Signs of empirical marginal and mixed fluctuations are expanded in
    # relative entropy about the independent product (two physical coordinates).
    kaa = 1-v/2-a*m+a*a
    kcc = (1-a*a)/2
    kac = -a*mp.sqrt(v)
    rhs = mp.matrix([mp.sqrt(v)*(m-2*a), v])
    gram = mp.matrix([[kaa, kac], [kac, kcc]])
    assert kaa>0 and mp.det(gram)>0
    optimizer = mp.lu_solve(2*gram, rhs)
    return -v+mp.fdot(rhs,optimizer)/2


def lower(e, excess, a):
    m = 2*e
    v = 2-m+excess
    def shape(p, precision):
        h1, h2 = raw(p, precision)
        return h1-m, h2-m*m-v
    p, precision = mp.findroot(shape,(mp.mpf('1.4'),mp.mpf('1.1')))
    value, variance = integral_rate(p, precision, e)
    assert abs(variance-v)<mp.mpf('1e-52')
    return value-a*a/4, curvature(m,v,a), curvature(m,v,0)


def main():
    assert __debug__
    eta = mp.mpf('.000025')
    a = mp.mpf('-.0001')
    with (HERE/'improved.csv').open() as f:
        targets = list(csv.DictReader(f))
    with (HERE/'bounds.csv').open() as f:
        baseline = {r['e']:r for r in csv.DictReader(f)}
    assert len(targets)==5 and len(baseline)==5
    for row in targets:
        e = mp.mpf(row['e'])
        value, gated_q2, open_q2 = lower(e,eta,a)
        upper, cap, _ = solve(e)
        assert gated_q2<0<open_q2
        for label, val in [('lower',value),('gain',value-cap),('width',upper-value)]:
            assert mp.mpf(row[label+'_lo'])<val<mp.mpf(row[label+'_hi'])
        base = baseline[row['e']]
        assert mp.mpf(base['U_lo']) < upper < mp.mpf(base['U_hi'])
        print(row['e'],'L',mp.nstr(value,43),'gain',mp.nstr(value-cap,27),
              'entropy q2, gated',mp.nstr(gated_q2,20),'ungated',mp.nstr(open_q2,20),flush=True)
    print('all 5 physical-coordinate lower, gain and width integrals agree; removing the Rayleigh gate reverses all 5 curvature signs')


if __name__=='__main__':
    main()
