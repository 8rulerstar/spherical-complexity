"""Numerical cross-check on the Gaussian pair excess, using an unfactored 6-by-6 covariance.

Run with Python and mpmath. This test uses finite samples, without interval arithmetic.
"""
import mpmath as mp


def contact_marks(p, u, maxima):
    m = (2 + u) / (1 + u)
    if u > p - 3:
        z = u * (1 + u / p) / (1 + u)
    elif maxima:
        z = (2 * mp.sqrt(1 + (p - 1) * u) - m) / p
    else:
        z = m * u * (1 + 2 * (p - 1) * u / p) / (2 + p * u)
    if maxima:
        z += mp.mpf(1) / 8192
    return m / 2, z


def direct(p, u, q, j, z):
    # Coordinates: two component values at n, the same two at n', and
    # both unit planar gradients pointing toward the opposite direction.
    terms = [(2, mp.mpf('.5'), j), (p, u / p, z)]
    a0 = 1 + u
    a1 = sum(k * c * q**(k - 1) for k, c, _ in terms)
    a2 = sum(k * (k - 1) * c * q**(k - 2) for k, c, _ in terms)
    cov = mp.matrix(6)
    cov[4, 4] = cov[5, 5] = a0
    cov[4, 5] = cov[5, 4] = (1 - q*q) * a2 - q * a1
    for i, (k, c, _) in enumerate(terms):
        cov[i, i] = cov[i+2, i+2] = c
        cov[i, i+2] = cov[i+2, i] = c * q**k
        cross = k * c * q**(k - 1) * mp.sqrt(1 - q*q)
        cov[i, 5] = cov[5, i] = cov[2+i, 4] = cov[4, 2+i] = cross
    target = mp.matrix([j, z, j, z, 0, 0])
    penalty = (target.T * mp.lu_solve(cov, target))[0] / 2
    singles = sum(y*y/c for k, c, y in terms)
    transverse = mp.log((1 - q*q)/(1 - (a1/a0)**2)) / 2
    return (transverse + singles - penalty) / q**4


def factored(p, u, q, z):
    x, t = q*q, q**(p-2)
    scalar = (1 - t) / (1 - x)
    lam = 1 / (1 + u)
    l = u * scalar * (2 + u + u*t) * lam**2
    t0 = 2/(1 + x) + p*u*t/(1 + x*t) + u*scalar
    eta = z - u*lam
    kernel = (x*l - mp.log1p(x*l)) / (2*(x*l)**2)
    leader = (l*l * kernel - (u*lam)**2/2 * (1/(1+x) + sum(x**i for i in range(p-3)))
              + (p/u)*eta**2*q**(p-4)/(1+q**p))
    residual = p*eta*q**(p-4)/(1+q**p) - u*lam*(1/(1+x)+(1-q**(p-4))/(1-x))
    return leader - x*residual**2/t0


def run():
    mp.mp.dps = 85
    samples = [(4,'1'), (5,'.5'), (5,'3.25'), (6,'5.25'), (7,'7.75'),
               (17,'46.25'), (99,'461'), (100,'467')]
    overlaps = ['-.99999999999','-.99','-.78','-.001','.001','.7','.99','.999999']
    worst = mp.mpf(0)
    count = 0
    for p, text in samples:
        u = mp.mpf(text)
        for raw in overlaps:
            q = mp.mpf(raw)
            for maxima in (False, True):
                j,z = contact_marks(p, u, maxima)
                rate = direct(p, u, q, j, z)
                gap = abs(rate - factored(p, u, q, z))
                assert gap < mp.mpf('1e-39') and rate < 0, (p, u, q, maxima, gap, rate)
                worst = max(worst, gap)
                count += 1
                if raw == '-.78' and maxima:
                    print('p',p,'u',text,'q',raw,'maxima upper energy; direct Delta/q^4',mp.nstr(rate,15))
    assert count == 128
    print('Numerical only:',count,'direct comparisons, max absolute difference',mp.nstr(worst,10))


if __name__ == '__main__':
    run()
