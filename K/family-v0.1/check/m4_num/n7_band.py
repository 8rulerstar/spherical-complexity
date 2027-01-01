# c1.tex:248, a even / b odd: maximum of L1 in the band near q=-p. Golden-section refinement in log(1-r).
import sys
from core import *
ns = mp.nstr
for b in (641, 2561, 10241, 40961):
    mp.mp.dps = 400
    a, rho = 4, mpf('0.6'); eps = mpf('0.45')/mp.sqrt(b); p = 1-eps; M = Model(a, rho, b); d = data(M, p)
    f = lambda x: L1(M, d, -(1-mp.exp(x)*p**(b-a))*p)        # x = log((1-r)/p^(b-a))
    xs = [mpf(i)/4 for i in range(-80, 81) if mp.exp(mpf(i)/4)*p**(b-a) < mpf(1)/2]; vals = [f(x) for x in xs]
    i = max(range(len(xs)), key=lambda j: vals[j])
    lo, hi = xs[max(i-1, 0)], xs[min(i+1, len(xs)-1)]
    gr = (mp.sqrt(5)-1)/2
    for _ in range(60):
        c1 = hi-gr*(hi-lo); c2 = lo+gr*(hi-lo)
        if f(c1) > f(c2): hi = c2
        else: lo = c1
    x = (lo+hi)/2; v = f(x)
    heur = -(1-d.v*d.t**2)/4*(p*d.b0/(b*d.t))**2
    print(f"b={b}: n={ns(d.n,4)} max L1 over band = {ns(v,5)} at (1-r)/p^(b-a) = {ns(mp.exp(x),5)}; heuristic = {ns(heur,5)}; max*b^2 = {ns(v*b*b,5)}; coarse profile (x=-4,-2,0,2,4): {[ns(f(mpf(t)),3) for t in (-4,-2,0,2,4)]}")
