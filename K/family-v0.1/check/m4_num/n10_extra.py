# Extra checks: T < Sigma(E) (thm (c), prop:c0(d): Sigma-T >= (1/4)log b - C), dT/dE = -beta (data.tex:399), |u-u_a|e^R (data.tex:126)
from core import *
mp.mp.dps = 60; ns = mp.nstr
def Sigma_y(M, E, y):
    S = mp.matrix([[M.x0(1), 1], [1, 1+M.B]]); dv = mp.matrix([E, y])
    return mpf(1)/2 + Theta(M.B, y) - (dv.T*mp.inverse(S)*dv)[0]/2
urange = []
for a, rho in [(3, '0.5'), (3, '0.05'), (5, '0.2'), (8, '0.8'), (20, '0.95')]:
    rho = mpf(rho); u_ = ua(a); ta = mp.sqrt(u_/(1-rho))
    for b in (2560, 40960, 10**6, 10**9):
        M = Model(a, rho, b); g = ta*mp.sqrt(rho/b)
        e1 = find_p(M, lambda e: data(M, 1-e).n - 1, g/3, 3*g, 120); e = e1
        while data(M, 1-e).T > 0: e *= mpf('0.97')
        eT = find_p(M, lambda x: data(M, 1-x).T, e, e/mpf('0.97'), 150)
        out = []
        for fr in ('0', '0.5', '1'):
            eps = eT + mpf(fr)*(e1-eT); d = data(M, 1-eps)
            gap = Sigma_y(M, d.E, d.y) - d.T
            hh = eps*mpf(10)**-20; dp = data(M, 1-eps-hh); dm = data(M, 1-eps+hh)
            ident = (dp.T-dm.T)/(dp.E-dm.E)/(-d.beta) - 1
            out.append(f"n={ns(d.n,3)}: Sigma(E,y)-T={ns(gap,5)} (minus log(b)/4: {ns(gap-mp.log(b)/4,4)}), dT/dE/(-beta)-1={ns(ident,2)}")
        print(f"a={a} rho={ns(rho,3)} b={b}: " + ' | '.join(out))
    for b in (2560, 10**6):
        M = Model(a, rho, b)
        for R in ('0.001', '0.01', '0.1', '1', '3', '10', '30'):
            d = data(M, 1-mpf(R)/b); urange.append((abs(d.u-u_)*mp.exp(mpf(R)), a, rho, b, R))
print("|u-u_a| e^R over", len(urange), "points (5 pairs, b=2560,1e6, R=1e-3..30): min", ns(min(urange)[0],3), "max", ns(max(urange)[0],3), " [data.tex:126 quotes 0.015..0.79 at its own 90 points]")
