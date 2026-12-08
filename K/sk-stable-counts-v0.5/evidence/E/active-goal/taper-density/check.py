"""Compare polynomial, continued-fraction, and edge-pivot evaluations."""
import math
import mpmath as mp
import numpy as np


def coefficients(M, s):
    size = math.ceil(M / s)
    m = 1.3442659518
    grid = np.linspace(0, M, size + 1)
    r = s * (1 / (1 + grid) - grid / (M * (1 + M)))
    raw_diag = -(r[:-1] - r[1:] + r[:-1] * r[1:]) / (2 + r[1:])
    d = np.r_[m, raw_diag]
    b = np.r_[(2 - m) * (1 + s), 1 + raw_diag]
    d[-1] -= min(s**5,(1-math.sqrt(b[-1]))**2 / 2)
    return d, b


def polynomial_density(d, b, theta):
    t = np.sqrt(b)
    c, S = np.cos(theta), np.sin(theta)
    x = 2*c
    prev = np.ones_like(theta)
    curr = (x-d[0])/t[0]
    for i in range(1, len(d)):
        prev, curr = curr, ((x-d[i])*curr-t[i-1]*prev)/t[i]
    return 1 / ((c*curr-t[-1]*prev)**2 + (S*curr)**2)


def continued_fraction_density(d, b, theta):
    x = 2*np.cos(theta)
    g = np.exp(-1j*theta)
    for diag, bond in zip(d[::-1], b[::-1]):
        g = 1 / (x - diag - bond*g)
    return -g.imag/np.sin(theta)


def upper_pivot(M, sf, wrong_sign):
    s = mp.mpf(str(sf))
    n = math.ceil(M / sf)
    m = mp.mpf('1.3442659518')
    d = 2-m
    def r(i):
        x = mp.mpf(M)*i/n
        return s * (1/(1+x) - x/(M*(1+M)))
    pivot = mp.mpf(1)
    for j in reversed(range(n)):
        u, w = r(j), r(j+1)
        diag = -(u-w+u*w)/(2+w)
        bond_squared = 1+diag
        if j == n-1:
            eta = min(s**5,(1-mp.sqrt(bond_squared))**2 / 2)
            diag += eta if wrong_sign else -eta
        pivot = 2-diag-bond_squared/pivot
        assert pivot > 0
    return d-d*(1+s)/pivot


def run():
    mp.mp.dps = 60
    count = 0
    for M in (2, 5, 8):
        for s in (.04, .02, .01):
            d, b = coefficients(M, s)
            tau = np.r_[np.geomspace(1e-5, .15, 128), np.linspace(.15, np.pi/2, 301)]
            theta = np.r_[tau, np.pi-tau]
            g = polynomial_density(d, b, theta)
            comparison = continued_fraction_density(d, b, theta)
            discrepancy = np.max(np.abs(g/comparison-1))
            assert discrepancy < 3e-6
            env = np.max(g*4*np.sin(np.minimum(theta,np.pi-theta)/2)**2)
            good = upper_pivot(M,s,False)
            bad = upper_pivot(M,s,True)
            assert good > 0 and bad < 0
            assert np.all(np.diff(b)>=0) and np.all(2+d[1:]-np.sqrt(b[:-1])-np.sqrt(b[1:])>=0)
            print(f'M={M} s={s:g} envelope={env:.8f} discrepancy={discrepancy:.2g} '
                  f'root_pivots=({float(good):.4g},{float(bad):.4g})')
            count += 1
    assert count == 9
    print(f'{count} two-evaluator comparisons, {count} reversed-detuning exterior witnesses')


if __name__ == '__main__':
    run()
