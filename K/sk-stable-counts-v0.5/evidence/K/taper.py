"""Two numerical checks of the explicit regularization in the cubic theorem.

The high-precision integrals use distance to the upper endpoint in square-root
coordinates. The second implementation uses adaptive binary64 semicircle-angle
integration and its own three-moment linear solve. This is a numerical check.
"""
from math import asin, cos, log, pi, sin, sqrt
from mpmath import mp
import numpy as np
from scipy.integrate import quad


def high_precision(s_text, k_text):
    mp.dps = 45
    s, k, m = map(mp.mpf, (s_text, k_text, '1.35'))
    d = 2 - m
    variance, r, atom = d * (1+s), m-1-s, s/(s+d)
    width = k*s*s
    bump_ranges = [(mp.sqrt(width)/2, mp.sqrt(3*width/4))]
    for a, b in [('.45', '.55'), ('.95', '1.05'), ('1.45', '1.55')]:
        bump_ranges.append((mp.mpf(a), mp.mpf(b)))

    def bump(t, limits):
        a, b = limits
        return max(0, 4*(t-a)*(b-t)/(b-a)**2)**3

    cuts = sorted({mp.mpf(0), mp.mpf(2), s**4, *[x for ab in bump_ranges for x in ab]})
    def integral(f):
        return mp.quad(lambda t: f(t)*t*t*mp.sqrt(4-t*t)/mp.pi, cuts)

    def x(t):
        return 2-t*t

    edge_mass = integral(lambda t: bump(t, bump_ranges[0]))
    def base(t):
        return d/((t*t+s**8)*(1+r*r-r*x(t))) + atom*bump(t, bump_ranges[0])/edge_mass

    target = mp.matrix([1, m, m*m+variance])
    repair = mp.matrix(3)
    lost = mp.matrix(3, 1)
    for h in range(3):
        lost[h] = target[h] - integral(lambda t: x(t)**h*base(t))
        for j, limits in enumerate(bump_ranges[1:]):
            repair[h, j] = integral(lambda t: x(t)**h*bump(t, limits))
    coefficients = mp.lu_solve(repair, lost)
    def density(t):
        return base(t) + sum(coefficients[j]*bump(t, ab) for j, ab in enumerate(bump_ranges[1:]))

    residual = [abs(integral(lambda t: x(t)**h*density(t))-target[h]) for h in range(3)]
    assert max(residual) < mp.mpf('1e-39')
    assert abs(lost[0]) > mp.mpf('1e-12')  # Dropping the repair violates the same mass equation.
    minimum_base = d/((4+s**8)*(1+abs(r))**2)
    assert min(coefficients) > -minimum_base  # The three interior supports are disjoint.
    cost = -integral(lambda t: mp.log(density(t)))/2
    optimum = (1+r*r)/4-mp.log(d)/2
    scaled_loss = (cost-optimum)/s**3
    assert 0 < scaled_loss < 5*(k+s)
    return float(scaled_loss)


def angle_integrals(s, k):
    m = 1.35
    d = 2-m
    r = m-1-s
    upper = (sqrt(k)*s/2, sqrt(3*k)*s/2)
    interior = [(.45, .55), (.95, 1.05), (1.45, 1.55)]
    breaks = sorted({0., pi, 2*asin(s**4/2),
                     *[2*asin(t/2) for pair in [upper]+interior for t in pair]})
    def integrate(fn):
        return sum(quad(lambda a: fn(a)*2*sin(a)**2/pi, low, high,
                        epsabs=4e-16, epsrel=3e-13, limit=200)[0]
                   for low, high in zip(breaks, breaks[1:]))
    def shape(angle, ab):
        a,b = ab
        loc = (2*sin(angle/2)-a)/(b-a)
        return (4*loc*(1-loc))**3 if 0 < loc < 1 else 0.
    def raw(angle):
        t2 = (2*sin(angle/2))**2
        return d/((t2+s**8)*((1-r)**2+r*t2))
    def mom(fn, h):
        return integrate(lambda a: (2*cos(a))**h*fn(a))

    v = d*(1+s)
    target = np.array([1, m, m*m+v])
    edge = np.array([mom(lambda a: shape(a,upper), h) for h in range(3)])
    atom_scale = (s/(s+d))/edge[0]
    base = np.array([mom(raw,h) for h in range(3)]) + atom_scale*edge
    response = np.array([[mom(lambda a: shape(a,ab),h) for ab in interior] for h in range(3)])
    amplitudes = np.linalg.solve(response,target-base)
    def density(a):
        return raw(a) + atom_scale*shape(a,upper) + sum(x*shape(a,ab) for x,ab in zip(amplitudes,interior))
    assert np.max(np.abs([mom(density,h)-y for h,y in enumerate(target)])) < 3e-14
    optimum = (1+r*r)/4-log(d)/2
    return (-integrate(lambda a: log(density(a)))/2-optimum)/s**3


if __name__=='__main__':
    assert __debug__
    for s in ('.02','.01'):
        values = []
        for kappa in ('.1','.01'):
            a=high_precision(s,kappa)
            b=angle_integrals(float(s),float(kappa))
            assert abs(a-b)<8e-9,(s,kappa,a,b)
            values.append(a)
            print(f's={s} kappa={kappa} excess/s^3 at 45 digits {a:.12f}; angle check {b:.12f}')
        assert values[0] > 8*values[1] > 0
