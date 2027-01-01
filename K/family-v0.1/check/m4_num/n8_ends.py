# Counterexample hunt for (C1) and (C2) at exponentially thin layers near the ends, which a uniform grid misses.
# (C1): q = +-p(1-e^x), x from log(1e-2) down to log(p^(3b));  (C2): c = +-(1-e^x) likewise.
# usage: n8_ends.py a rho b point(T0+|n0.95)
import sys
from core import *
a = int(sys.argv[1]); rho = mpf(sys.argv[2]); b = int(float(sys.argv[3])); pt = sys.argv[4]
mp.mp.dps = 50
M = Model(a, rho, b); ta = mp.sqrt(ua(a)/(1-rho)); g = ta*mp.sqrt(rho/b)
e1 = find_p(M, lambda e: data(M, 1-e).n - 1, g/3, 3*g, 80); e = e1
while data(M, 1-e).T > 0: e *= mpf('0.97')
eT = find_p(M, lambda x: data(M, 1-x).T, e, e/mpf('0.97'), 100)
eps = find_p(M, lambda x: data(M, 1-x).T - mpf('1e-4'), eT, e1, 100) if pt == 'T0+' else find_p(M, lambda x: data(M, 1-x).n - mpf(pt[1:]), eT, e1, 100)
p = 1-eps; R = b*eps
mp.mp.dps = int(8*float(R)/2.3) + 80          # layers down to p^(3b) need more digits
M = Model(a, rho, b); d = data(M, p); ns = mp.nstr
xlo = 3*b*mp.log(p); xhi = mp.log(mpf('0.01')); N = 240
res = {}
for sg in (1, -1):
    best = None; bad = 0
    for i in range(N+1):
        x = xlo + (xhi-xlo)*i/N
        try: v = L1(M, d, sg*p*(1-mp.exp(x)))
        except Exception: bad += 1; continue
        if best is None or v > best[0]: best = (v, x)
    res[('L1', sg)] = (best, bad)
base = L2base(M, d)
for sg in (1, -1):
    best = None; bad = 0
    for i in range(N+1):
        x = xlo + (xhi-xlo)*i/N
        try: v = L2(M, d, p + eps*sg*(1-mp.exp(x)), base)
        except Exception: bad += 1; continue
        if best is None or v > best[0]: best = (v, x)
    res[('L2', sg)] = (best, bad)
print(f"a={a} rho={ns(rho,3)} b={b} pt={pt} n={ns(d.n,4)} R={ns(d.R,5)} T={ns(d.T,3)} dps={mp.mp.dps}: " + ' ; '.join(f"max {k[0]} near {'+' if k[1]>0 else '-'}end = {ns(v[0][0],5)} at log(1-|.|)={ns(v[0][1],4)} (range {ns(xlo,4)}..{ns(xhi,3)}, unmeasured {v[1]})" for k, v in res.items()))
