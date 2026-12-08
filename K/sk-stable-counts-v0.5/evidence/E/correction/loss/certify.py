"""Explicit slack loss and zero-overlap curvature with directed scalar arithmetic."""
import csv
import sys
from decimal import Decimal as D
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE.parents[1] / "field"))
from field_rates import terms
from interval_normal import Interval as I

p = I.point
ENERGIES = tuple(map(D, (
    ".69", ".70", ".72", ".74", ".745", ".7456", ".74564", ".745644",
    ".74564467", ".74564467728", ".75",
)))
EPSILONS = tuple(map(D, (".03", ".01", ".001", ".0001", ".00001", ".000001", "1e-8", "1e-9", "1e-11", "1e-13")))


@lru_cache(maxsize=None)
def rate(depth, eps):
    e, m, v = p(depth), p(2*depth), p(2-2*depth-eps)
    def residual(t):
        _, _, u, V = terms(p(t))
        return V - v*(u/m).square()

    lo, hi = D(".5"), D("3.5")
    for _ in range(108):
        mid = (lo+hi)/2
        sign = residual(mid)
        if sign.lower > 0:
            lo = mid
        elif sign.upper < 0:
            hi = mid
        else:
            raise ArithmeticError(("shape enclosure", depth, eps, mid))
    assert residual(lo).lower > 0 > residual(hi).upper
    t = I(lo, hi)
    Phi, s, u, _ = terms(t)
    a = (u/m).square()
    J = (2*Phi).ln() - a.ln()/2 + (1-t*s-v)/2-e.square()
    # The factored sign remains transparent arbitrarily close to the exact cap.
    Rqq = -p(eps)*v*(2-v+m)/(2-v)
    assert a.lower > 1
    return J, Rqq, (a-1)/2


def loss(depth, eps):
    J, _, slope = rate(depth,D(0))
    Jeps, curv, inner_slope = rate(depth,eps)
    delta = J-Jeps
    assert delta.lower > 0 and curv.upper < 0
    assert (delta-eps*slope).lower > 0
    assert (eps*inner_slope-delta).lower > 0
    return J,Jeps,delta,curv,slope,inner_slope


def zero_bracket():
    lo, hi = D(".755"), D(".757")
    for _ in range(86):
        mid = (lo+hi)/2
        score = rate(mid,D(0))[0]
        if score.lower > 0:
            lo = mid
        elif score.upper < 0:
            hi = mid
        else:
            raise ArithmeticError(("zero enclosure",mid,score))
    assert rate(lo,D(0))[0].lower>0>rate(hi,D(0))[0].upper
    return lo,hi


def at_most(value, bound):
    if value.upper <= bound:
        return True
    if value.lower > bound:
        return False
    raise ArithmeticError("insufficient interval separation")


def main():
    records = []
    for e in ENERGIES:
        K0 = rate(e,D(0))[1]
        assert K0.lower == K0.upper == 0
        for ep in EPSILONS:
            fields = loss(e,ep)
            records.append([e, ep, 2-2*e-ep,
                            *(v for z in fields for v in (z.lower,z.upper)),
                            fields[3].lower/2,fields[3].upper/2])
    assert len(records)==len(ENERGIES)*len(EPSILONS)
    with (HERE/'loss.csv').open('w') as out:
        w = csv.writer(out)
        w.writerow(['e','epsilon','v',*[n+'_'+end for n in
            ['J0','J_epsilon','loss','Rqq','outer_dJ_dv','inner_dJ_dv']
            for end in ['lo','hi']], 'q2_coefficient_lo','q2_coefficient_hi'])
        w.writerows(records)
    lo,hi=zero_bracket()
    check=rate(D('.7575'),D(0))[0]
    assert lo > D('.75595746854416') and hi < D('.75595746854418')
    assert D('-.00335304')<check.lower<check.upper<D('-.00335303')
    with (HERE/'zero.csv').open('w') as out:
        w=csv.writer(out)
        w.writerow(('quantity','lo','hi'))
        w.writerow(('zero_e',lo,hi));w.writerow(('J(.7575)',check.lower,check.upper))
    print('cap zero enclosure',lo,hi)
    print('J(.7575)',check.lower,check.upper)
    print('finite-slack rows',len(records))
    for ep,correct,wrong in [(D('.001'), D('.0001208265212702'), D('.0001208265212699'))]:
        delta=loss(D('.70'),ep)[2]
        assert at_most(delta,correct) and not at_most(delta,wrong)
        print('loss(.70,.001)',delta,'bound',correct,'PASS; tightened bound',wrong,'FAIL')
    # At both endpoints a monotone zero would require opposite signs.
    changed = D('.7575')
    assert not (rate(changed-D('1e-7'),D(0))[0].lower>0)
    print('positive sign at shifted left zero-bracket endpoint FAIL',rate(changed-D('1e-7'),D(0))[0])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()
