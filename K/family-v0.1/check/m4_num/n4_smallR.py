# Is there a second component of {T>0, n<1} at small R (R<3 log b)?  usage: n4_smallR.py a rho b...
import sys
from core import *
mp.mp.dps = 50
a = int(sys.argv[1]); rho = mpf(sys.argv[2])
for bs in sys.argv[3:]:
    b = int(float(bs)); M = Model(a, rho, b); N = 1200
    lo = mp.log(mpf(10)**-4); hi = mp.log(3*mp.log(b)); found = []; nmin = None; Tmax = None
    for i in range(N+1):
        R = mp.exp(lo+(hi-lo)*i/N); d = data(M, 1-R/b)
        if d.n < 1 and (Tmax is None or d.T > Tmax[0]): Tmax = (d.T, R, d.n)
        if d.T > 0 and d.n < 1: found.append((R, d.n, d.T, d.t2v))
    if found:
        print(f"a={a} rho={rho} b={b}: {{T>0,n<1}} NONEMPTY for R<3log b: R in [{mp.nstr(found[0][0],4)},{mp.nstr(found[-1][0],4)}], n in [{mp.nstr(min(f[1] for f in found),4)},{mp.nstr(max(f[1] for f in found),4)}], max T={mp.nstr(max(f[2] for f in found),3)}, t2v in [{mp.nstr(min(f[3] for f in found),4)},{mp.nstr(max(f[3] for f in found),4)}]")
    else:
        print(f"a={a} rho={rho} b={b}: empty for R in [1e-4, 3 log b]; max T on {{n<1}} there = {mp.nstr(Tmax[0],4) if Tmax else None} at R={mp.nstr(Tmax[1],4) if Tmax else None} n={mp.nstr(Tmax[2],4) if Tmax else None}")
