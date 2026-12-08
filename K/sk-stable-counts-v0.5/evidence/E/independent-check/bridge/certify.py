"""Exact shared-sum identities and directed finite-size bridge controls."""
from decimal import Decimal as D
from fractions import Fraction as Q
from pathlib import Path
import csv
import sys

P = Path(__file__).absolute().parent
sys.path.insert(0, str(P.parents[1] / "field"))
from interval_normal import Interval as I, _normal_cdf, _density

def fields(n, k):
    # A signed symmetric integer matrix suffices to check the algebraic identities.
    x = [1 if i % 3 else -1 for i in range(n)]
    y = [xi if i < k else -xi for i, xi in enumerate(x)]
    hx, hy = [0]*n, [0]*n
    L = 0
    for i in range(n):
        for j in range(i+1, n):
            J = (3*i+2*j+i*j) % 13-5+3*(i==0 and j==k)
            ax, ay = J*x[i]*x[j], J*y[i]*y[j]
            hx[i] += ax
            hx[j] += ax
            hy[i] += ay
            hy[j] += ay
            if i < k <= j:
                L += ax
    assert sum(hx)-sum(hy) == 4*L and L != 0
    assert sum(a-b for a,b in zip(hx[:k],hy[:k])) == 2*L
    assert sum(a-b for a,b in zip(hx[k:],hy[k:])) == 2*L
    assert sum(hx)-sum(hy) != 2*L
    return L

def check():
    p = I.point
    # At n=4, k=2 each conditional hard-stability event reduces to four
    # independent N(0,1/2) thresholds. L here is the unscaled shared sum.
    out = []
    for L in ("0", ".04", ".08", ".2", "1"):
        l = p(L)
        tail = _normal_cdf(-l / p(2).sqrt())
        log_cond_ratio = 4*(2*tail).ln()
        log_joint_ratio = log_cond_ratio-l.square()/2
        if D(L) > 0:
            assert (log_joint_ratio+l.square()/2).upper < 0
        out.append([L, log_cond_ratio.lower, log_cond_ratio.upper, log_joint_ratio.lower, log_joint_ratio.upper])
    # Displaced maximum at a nonzero sum is tested on precisely that density.
    assert out[1][-1] < out[0][-2]
    print("FAIL displaced density maximum at L=.04 versus L=0; log ratio",out[1][-2:])
    with (P/'finite-check.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow(('L','log_F_over_F0_lo','log_F_over_F0_hi','log_joint_over_joint0_lo','log_joint_over_joint0_hi'))
        w.writerows(out)

    # Equal-center support versus unequal-center support, with the original
    # energy/stability/variance gates. Bound the Gaussian mass of an explicit box.
    width, radius = Q(1,1000), Q(1,2000)
    target1, target2, mean = Q('.71'), Q('.69'), Q('1.4')
    L = Q('.04')
    def allowed(l):
        return abs((target1-target2)-l/2) < 2*width
    assert not allowed(Q(0)) and allowed(L)
    assert mean/2 + L/4 == target1 and mean/2 - L/4 == target2
    assert radius/2 < width and mean-radius-L/2-radius > 0 and 2*radius**2 < Q('.5')
    r=p('.0005')
    # Each independent variable has standard deviation 1/2.
    mass=(4*r*_density(2*(p('1.4')+r))).square()*(4*r*_density(2*r)).square()
    assert mass.lower > D('1e-16')
    print("FAIL unequal centers have mode at zero: F(0)=0; F(.04) >=",mass.lower)
    gamma = Q('.07')/((1-Q('.98')**2)/4)
    narrow = 6
    w = Q('.99')
    def residual(tilt):
        return w*(1-w)*tilt-Q('.07')
    assert residual(narrow) < 0 and residual(gamma)==0
    print("FAIL Gaussian reference Legendre stationary point in [-6,6] at |q|=.98, ell=.07; residual(6)",residual(narrow),"root",gamma)

    for n,k in [(4,2),(400,396),(400,4)]:
        print("gauge identity checked",n,k,fields(n,k))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions.")
    check()
