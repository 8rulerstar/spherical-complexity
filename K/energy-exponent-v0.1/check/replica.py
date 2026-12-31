"""Comparison with the one-step replica formula of Kent-Dobias and Kurchan, arXiv:2207.06161, their (40) and (50).
At fixed energy the action is made stationary in (beta, r_d, c_1, x) by Newton iteration started 1-2% away from the
data of the paper, and the result is compared with eq. (1.3). High precision floating point, not part of the proof."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, log, sqrt, findroot, diff, nstr
from identities import Mix, data, theta
mp.dps = 32
POINTS = [((4,40,'.15'),('.893','.904','.9095')), ((3,20,'.2'),('.795','.81','.823')), ((3,30,'.15'),('.83','.85')), ((4,60,'.12'),('.907','.92')), ((3,100,'.03'),('.932','.943'))]
def action(xi, E, b, r, p, x):   # energy convention of the paper (maxima); mu from (40)
    one = mpf(1); B = xi(2, one); mu = 1/r + r*B; a = 1 + b/r*(1-p)
    return (theta(B, mu) + 1 - b*E - mu*r + b*r/2 + r*r*B/2 + log(r)
            + (b*b*(xi(0, one) - (1-x)*xi(0, p)) + log(a) + log((a + b/r*x*p)/a)/x)/2)
if __name__ == '__main__':
    worst = mpf(0); n = 0
    for mix, ps in POINTS:
        xi = Mix(*mix)
        for p in map(mpf, ps):
            D = data(xi, p); z0 = (D['be'], D['m'], p, D['b0']/D['be'])
            f = lambda *z: [diff(lambda s: action(xi, D['E'], *[s if i == j else z[i] for i in range(4)]), z[j]) for j in range(4)]
            z = findroot(f, (z0[0]*mpf('1.01'), z0[1]*mpf('.99'), 1-(1-z0[2])*mpf('1.02'), z0[3]*mpf('1.01')), tol=1e-22, maxsteps=60)
            S = action(xi, D['E'], *z); e = max(abs(S - D['T']), abs(z[2] - p)); worst = max(worst, e); n += 1
            print('t^%d+%s t^%d' % (mix[0], mix[2], mix[1]), 'c_1', nstr(z[2], 8), 'replica', nstr(S, 12), 'eq. (1.3)', nstr(D['T'], 12), 'difference', nstr(S - D['T'], 2))
            assert e < mpf(10)**-18
    print(n, 'points, largest difference in value or overlap', nstr(worst, 2))
