"""Cover the ungated variance trial throughout the correlated energy interval."""
from fractions import Fraction
from math import exp, log, log1p, pi, sqrt
from scipy.integrate import quad
from flint import arb, ctx

ctx.prec = 120


def ball(fraction):
    return arb(fraction.numerator) / fraction.denominator


def data(t):
    cdf = (-t / arb(2).sqrt()).erfc() / 2
    mills = (-t**2 / 2).exp() / ((2 * arb.pi()).sqrt() * cdf)
    m = t + mills
    v = 1 - m * mills
    d = 2 - m
    u = (v / d - 1).max(0)
    annealed = (2 * cdf).log() + t**2 / 2 - t * m + m**2 / 4
    trial = annealed - (u.log1p() - u + u**2 / 2) / 2
    return m, v, d, trial


def quadrature(t):
    weight = lambda h: exp(-h*h/2 + t*h)
    moments = [quad(lambda h: h**j*weight(h), 0, 25, epsabs=2e-13,
                    epsrel=2e-13)[0] for j in (0, 1, 2)]
    m = moments[1] / moments[0]
    v = moments[2] / moments[0] - m*m
    u = max(0, v/(2-m) - 1)
    return m/2, log(2*moments[0]/sqrt(2*pi)) - t*m + m*m/4 - (log1p(u)-u+u*u/2)/2


def passes(t, floor):
    m, v, d, trial = data(t)
    u = (v/d-1).max(0)
    gap_to_cap = (arb(2).log()-arb(1)/2-u.log1p()+u-u*u/2)/2
    return v > 0 and v < 2*d and m > 4/arb.pi() and trial > floor and gap_to_cap > arb(".04")


if __name__ == '__main__':
    left, right = Fraction('1.08'), Fraction('1.36')
    assert data(ball(left))[0]/2 < arb('.672') and data(ball(right))[0]/2 > arb('.7632')
    n = 2800
    bottom = arb(1)
    for j in range(n):
        l, h = [left + (right-left)*i/n for i in (j, j+1)]
        t = ball(l).union(ball(h))
        assert passes(t, arb('.006')), (l, h)
        bottom = min(bottom, data(t)[3].lower())
    witness = ball(right)
    assert not passes(witness, arb('.0074')) and data(witness)[3] < arb('.0074')
    print(n, 'adjacent rational cells, trial lower', bottom, 'over', left, right)
    print('same lower checker with .0074 rejected at', right, data(witness)[3])
    for j in (0, n//2, n):
        t = left + (right-left)*j/n
        numerical = quadrature(float(t))
        m, _, _, trial = data(ball(t))
        assert abs(numerical[0] - float(m/2)) < 2e-13 and abs(numerical[1] - float(trial)) < 2e-13
        print('independent half-line integral', float(t), *numerical)
