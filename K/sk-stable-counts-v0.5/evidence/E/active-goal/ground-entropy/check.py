"""Enclose the square-root constant and test binary perturbations by independent integrals."""
from math import cosh, exp, log, log1p, pi, sqrt
from flint import arb, ctx
from scipy.integrate import quad

ctx.prec = 160
c = arb.pi()/arb(6).sqrt()
def below(x, threshold):
    return x < arb(threshold)
assert below(c/1000, '.00128255')
assert not below(c/1000, '.00128254')
var_ref = arb.pi()**2 / 12
# sech^2 series on the positive half line. Alternating sums rigorously
# bracket the integral of x^2 sech^2 x, and converge without a tail model.
def alt(n):
    return sum((1 if j % 2 else -1)/arb(j)**2 for j in range(1,n+1))
lo, hi = alt(4096), alt(4097)
assert lo < var_ref < hi and hi - lo < arb('1e-7')
assert not lo < var_ref * arb('1.01') < hi
num_var = quad(lambda t: t*t/cosh(t)**2, 0, 40, epsabs=2e-13)[0]
assert abs(num_var - pi*pi/12)<1e-12
print('square-root constant:', c)
print('upper at P-1e-6:', c/1000, 'threshold .00128255 accepted, .00128254 rejected')
print('variance alternating enclosure:', lo, hi, 'separate quadrature', num_var)

def lse(a,b):
    return max(a,b)+log1p(exp(-abs(a-b)))

def logistic_upper(j, amp):
    # Integrate out one logistic variable by the exact binary identity.
    def f(l):
        return amp*lse(abs(amp*l+j)/amp, abs(amp*l-j)/amp)/cosh(l)**2
    return quad(f, 0, 40, points=[j/amp], epsabs=2e-12)[0]

def independent_upper(j, amp):
    # With independent unbiased signs, |L_i| >=0, the maximization
    # benefits by min(J,|L1|,|L2|) after averaging the signs.
    # Equivalently it gives 2 E|amp L| + E[(J-min(|amp L1|,|amp L2|))_+].
    return 2*amp*log(2) + quad(lambda t: 1-(2/(1+exp(2*t/amp)))**2,
                              0, j, epsabs=2e-12)[0]

for coupling in (0.05,0.7,2.0):
    raw=log(4*cosh(coupling))
    for scale in (1,.85):
        value = logistic_upper(coupling,scale)
        direct = independent_upper(coupling,scale)
        assert abs(value-direct)<1e-11
        if scale==1: assert value>=raw
        if scale==.85 and coupling==.05: assert value<raw
        print('two spins: J',coupling,'noise scale',scale,'logZ',raw,
              'perturbed upper',round(value,12),'passes',value>=raw)
