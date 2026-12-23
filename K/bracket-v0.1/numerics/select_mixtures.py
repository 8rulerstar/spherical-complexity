"""Selection of the 53 mixtures from the grid of 288: floating point search for E1, b, q, t0, then an interval check.
The interval check that the paper relies on is ../verify; this file documents the selection."""
import sys, warnings; warnings.filterwarnings('ignore')
from fractions import Fraction as Fr
from mpmath import iv, mp
from multiprocessing import Pool
from general_scan import scan, closed
import numpy as np
def cert(co, E, b, q, q0, n=12000):
    iv.dps = 25; I = lambda f: iv.mpf(f.numerator)/f.denominator; c = {k: I(v) for k, v in co.items()}; E, b, q, Q0 = I(E), I(b), I(q), I(q0); one = iv.mpf(1)
    X = lambda t, j=0: sum(a*int(np.prod([k-i for i in range(j)], dtype=object))*t**(k-j) for k, a in c.items() if k >= j)
    x0, a, x2 = X(one), X(one, 1), X(one, 2); assert (x2-a).a > 0; bh = 1/(x0+a*a/(x2-a)); dh = bh*a/(x2-a); mu = E*(bh*a+(a+x2)*dh)
    bulk = (mu*mu).b < (4*x2).a; S = iv.log(x2/a)/2+mu*mu/(4*x2)-E*E*(bh+dh*(bh*a+(a+x2)*dh))/2; loc = (E*(bh+2*dh)).b < ((a+2*c[2])/(iv.sqrt(2*c[2])*a)).a
    r = 1-q*q; w = X(q, 1)**2*r/a; z = lambda t: X(q*q+r*t)-w*t; P = (b*b*(z(one)-z(Q0))+Q0/(1-Q0)+iv.log(1-Q0))/2; C = Q0/(1-Q0)**2-1/(1-Q0); G0 = -b*b*z(Q0)+Q0*Q0/2/(1-Q0)**2
    def g(u):
        v = []
        if u.a <= Q0.b: v.append((-b*b*z(u)+u*u/2/(1-Q0)**2-G0).a)
        if u.b >= Q0.a: v.append((-b*b*z(u)+Q0*Q0/2/(1-Q0)**2+C*(u-Q0)-iv.log(1-u)+iv.log(1-Q0)-G0).a)
        return min(v)
    low = min(g(iv.mpf([(iv.mpf(i)/n).a, (iv.mpf(i+1)/n).b])) for i in range(n-1)); end = (-b*b*x0-abs(C)-iv.log(one/n)+iv.log(1-Q0)-G0).a; low = min(low, end, 0)
    ex = iv.log(r)/2+b*E*(bh*X(q)+dh*q*X(q, 1))+P+iv.mpf(low)/2-b*b*x0/2
    return bulk, S.a > 0, loc, ex.a > 0, float(ex.a)
def job(co):
    f = {k: float(v) for k, v in co.items()}; x = closed(f); s = x[0]**-.5; B = scan(f, np.arange(.7, 2.4, .1)*s, np.arange(.06, .99, .03))
    for h in (.02, .004): B = scan(f, B[1]+h*np.arange(-5, 6), np.clip(B[2]+h*np.arange(-5, 6), .01, .995))
    E1 = Fr(int(np.ceil((B[0]+.0015)*1000)), 1000)
    if float(E1) >= min(x[5], x[6]): return co, None, x
    a = (E1, Fr(round(B[1]*1000), 1000), Fr(round(B[2]*1000), 1000), Fr(round(B[3]*10**5), 10**5)); return co, (a, cert(co, *a)), x
if __name__ == '__main__':
    J = []
    for m, p in ((3, 8), (3, 12), (3, 20), (3, 40), (4, 20), (4, 40)):
        for c in range(1, 7):
            for w in range(2, 10): C = Fr(c, 10); W = Fr(w, 10); J.append({2: C, m: (1-C)*W, p: (1-C)*(1-W)})
    n = k = 0; bad = []
    with Pool() as P:
        for co, r, x in P.imap(job, J, 1):
            if r is None: n += 1; continue
            if all(r[1][:4]): k += 1; print('xi:', ' + '.join(f'{v} q^{e}' for e, v in co.items()), '| E1 b q q0 =', *map(str, r[0]), '| excess ~ %.2g | E_loc %.4f bulk %.4f' % (r[1][4], x[6], x[5]), flush=True)
            else: bad.append((co, r[1]))
    print('tested', len(J), '| certified', k, '| no candidate (threshold above E_loc or E_b)', n, '| condition failed', len(bad)); from collections import Counter; print(Counter(b[1][:4] for b in bad))
