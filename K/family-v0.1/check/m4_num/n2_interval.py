# Theorem (a) and intro asymptotics: structure of {T>0, n<1} in eps=1-p, monotonicity, energy length, expansion of T.
# usage: n2_interval.py a rho b [b ...]
import sys
from core import *
mp.mp.dps = 30
a = int(sys.argv[1]); rho = mpf(sys.argv[2])
u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho))
C = lambda n: -mpf(1)/2 - 1/(2*n*n) - mp.log(n)
R0 = lambda n: n*n*mp.exp(1 + w/2 + 1/(n*n))
for bs in sys.argv[3:]:
    b = int(float(bs)); M = Model(a, rho, b)
    N = 1500; lo = mp.log(mpf(10)**-3/b); hi = mp.log(mpf(1)/2)
    rows = []
    for i in range(N+1):
        eps = mp.exp(lo + (hi-lo)*i/N); d = data(M, 1-eps); rows.append((eps, d))
    ok = [(d.T > 0 and d.n < 1) for _, d in rows]
    segs = []; i = 0
    while i <= N:
        if ok[i]:
            j = i
            while j < N and ok[j+1]: j += 1
            segs.append((i, j)); i = j+1
        else: i += 1
    print(f"== a={a} rho={rho} b={b}: {len(segs)} segment(s) of {{T>0,n<1}} on eps in [1e-3/b, 0.5]")
    for (i, j) in segs:
        e1, d1 = rows[i]; e2, d2 = rows[j]
        print(f"   eps {mp.nstr(e1,5)}..{mp.nstr(e2,5)}  R {mp.nstr(d1.R,5)}..{mp.nstr(d2.R,5)}  n {mp.nstr(d1.n,4)}..{mp.nstr(d2.n,4)}  T {mp.nstr(d1.T,3)}..{mp.nstr(d2.T,3)} t2v {mp.nstr(d1.t2v,4)}..{mp.nstr(d2.t2v,4)}")
    # near branch: first segment (smallest eps). exact ends by bisection
    if not segs: continue
    i, j = segs[0]
    fT = lambda e: data(M, 1-e).T
    eT = find_p(M, fT, rows[max(i-1,0)][0], rows[i][0], 90) if i > 0 else rows[i][0]
    res = {}
    for nt in ['0.9', '0.95', '0.99', '1']:
        fn = lambda e: data(M, 1-e).n - mpf(nt)
        if j < N and fn(rows[min(j+1,N)][0]) > 0 and fn(eT) < 0:
            res[nt] = find_p(M, fn, eT, rows[min(j+1,N)][0], 90)
    dT = data(M, 1-eT)
    print(f"   T=0 end: eps={mp.nstr(eT,12)} R={mp.nstr(dT.R,7)} n={mp.nstr(dT.n,6)}  R/(t_a sqrt(2 rho b/log b))={mp.nstr(dT.R/(ta*mp.sqrt(2*rho*b/mp.log(b))),5)}  (1/n^2)/(0.5 log b)={mp.nstr(1/dT.n**2/(mp.log(b)/2),5)}  R/R0(n)={mp.nstr(dT.R/R0(dT.n),6)}")
    for nt, e in res.items():
        dd = data(M, 1-e)
        print(f"   n={nt}: eps={mp.nstr(e,12)} R={mp.nstr(dd.R,7)} T={mp.nstr(dd.T,6)} R/(n t_a sqrt(rho b))={mp.nstr(dd.R/(mpf(nt)*ta*mp.sqrt(rho*b)),6)}  dE={mp.nstr(dT.E-dd.E,6)} dE/sqrt(rho log b/(2b))={mp.nstr((dT.E-dd.E)/mp.sqrt(rho*mp.log(b)/(2*b)),5)}  R<=1.15 sqrt(rho) tmax sqrt(b): {dd.R <= mpf('1.15')*mp.sqrt(rho)*mp.sqrt(mpf(2)**(a-3)/(1-rho))*mp.sqrt(b)}")
    # monotonicity + expansion on [eT, eps(n=1)] if available
    top = res.get('1', rows[j][0]); K = 200
    prev = None; monoE = monoT = monon = True; rat = []; errE = []
    for q in range(K+1):
        e = eT + (top-eT)*q/K; d = data(M, 1-e)
        if prev is not None:
            if not d.T > prev.T: monoT = False
            if not d.E < prev.E: monoE = False
            if not d.n > prev.n: monon = False
        prev = d
        Tinf = mp.log(d.R)/2 + C(d.n) - w/4
        rat.append((d.T - Tinf)*d.R)
        ha = (1+w)/(a*ta)
        errE.append((d.E - (ha + rho*ta/d.R + e/(2*ta)))*b)
    print(f"   on [T=0, n=1]: T increasing in eps: {monoT}, E decreasing: {monoE}, n increasing: {monon};  (T-T_inf)*R in [{mp.nstr(min(rat),4)}, {mp.nstr(max(rat),4)}];  (E-E_asym)*b in [{mp.nstr(min(errE),4)}, {mp.nstr(max(errE),4)}]")
