"""Directed forward and reverse information costs of a common GOE edge direction."""
from pathlib import Path
import csv
import sys
from flint import acb, arb as A, ctx

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / 'E/active-goal/directions'))
from verify import parameters

ctx.prec = 150
depths = ('.675', '.68', '.69', '.70', '.72')
root2 = A(2).sqrt()
norm = (2*A.pi()).sqrt()


def cdf(x):
    return (-x/root2).erfc()/2


def masses(depth):
    m, d, _, a, t, v, p, c2 = parameters(A(depth))
    slope = p.sqrt()*d/v
    center_h = t/a.sqrt()
    center_y = p.sqrt()+slope*(center_h-m)
    var_y = c2+slope*slope/a
    cov = slope/a
    cond_sd = (1/a-cov*cov/var_y).sqrt()
    assert cond_sd > 0 and c2 > 0
    denom = norm*var_y.sqrt()*cdf(t)

    def density(x):
        y = x-center_y
        return (-y*y/(2*var_y)).exp()*cdf((center_h+cov*y/var_y)/cond_sd)/denom

    law = []
    normal = []
    for i in range(16):
        left, right = A(i)/4, A(i+1)/4
        # The complex integrand is entire in its integration variable.
        value = acb.integral(lambda x, _: density(x)+density(-x), left, right,
                             rel_tol=1e-26, abs_tol=1e-28)
        assert value.imag.contains(0) and value.real.rad() < A('1e-21')
        law.append(value.real)
        normal.append(2*(cdf(right)-cdf(left)))
    law.append(1-sum(law))
    normal.append(1-sum(normal))
    assert len(law) == 17 and min(law)>0 and min(normal)>0
    return law, normal


def information(a,b):
    return sum(x*(x/y).log() for x,y in zip(a,b))


def write_table():
    result=[]
    for depth in depths:
        law,gaussian = masses(depth)
        forward = information(law,gaussian)
        reverse = information(gaussian,law)
        assert forward>0 and reverse>0 and max(forward.rad(),reverse.rad())<A('1e-19')
        print(depth,'forward',forward,'reverse',reverse,flush=True)
        result.append([depth,forward.str(22),reverse.str(22)])
    assert len(result)==5
    last_forward=A(result[-1][1])
    def test_threshold(rate, threshold):
        difference=rate-A(threshold)
        assert not difference.contains(0)
        return difference>0
    assert test_threshold(last_forward,'.0002415')
    assert not test_threshold(last_forward,'.0002416')
    print('same finite-bin forward estimator at .72 accepts .0002415 and rejects .0002416;',last_forward)
    with (here/'costs.csv').open('w',newline='') as out:
        writer=csv.writer(out);writer.writerow(['e','forward_17_bins','reverse_17_bins']);writer.writerows(result)

if __name__=='__main__':
    write_table()
