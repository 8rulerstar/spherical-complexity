# Miscellaneous numbers of the manuscript. usage: n6_misc.py item   (item = band | t2v | kappa | G | c3c | l1max)
import sys
from core import *
from c3 import *
item = sys.argv[1]; ns = mp.nstr
def near_point(a, rho, b, nt):
    mp.mp.dps = 50
    M = Model(a, rho, b); ta = mp.sqrt(ua(a)/(1-mpf(rho))); g = ta*mp.sqrt(mpf(rho)/b)
    e1 = find_p(M, lambda e: data(M, 1-e).n - 1, g/3, 3*g, 80); e = e1
    while data(M, 1-e).T > 0: e *= mpf('0.97')
    eT = find_p(M, lambda x: data(M, 1-x).T, e, e/mpf('0.97'), 100)
    eps = eT if nt == 'T0' else find_p(M, lambda x: data(M, 1-x).n - mpf(nt), eT, e1, 100)
    p = 1-eps; set_dps_for(b, p, 60); M = Model(a, rho, b); return M, data(M, p)
if item == 'band':      # c1.tex:248 : a=4, rho=0.6, eps*sqrt(b)=0.45, b odd; max of L1 over the band 1-r^2 = O(p^(b-a)) near q=-p
    for b in (641, 2561, 10241, 40961):
        mp.mp.dps = 320
        a, rho = 4, mpf('0.6'); eps = mpf('0.45')/mp.sqrt(b); p = 1-eps; M = Model(a, rho, b); d = data(M, p)
        best = None
        for i in range(-60, 61):
            s = mpf(10)**(mpf(i)/10); r = 1 - s*p**(b-a)
            if r <= 0: continue
            v = L1(M, d, -r*p)
            if best is None or v > best[0]: best = (v, s)
        heur = -(1-d.v*d.t**2)/4*(p*d.b0/(b*d.t))**2
        print(f"b={b}: n={ns(d.n,4)} T={ns(d.T,4)} max L1 over band = {ns(best[0],4)} at 1-r = {ns(best[1],3)}*p^(b-a); heuristic = {ns(heur,4)}; max*b^2 = {ns(best[0]*b*b,4)}")
elif item == 't2v':     # assembly.tex:42 : (8,0.2,2560), n=0.6, t^2 v=1.33, R=3.7, c(h,lambda)=0.0038
    mp.mp.dps = 60; M = Model(8, '0.2', 2560)
    prev = None
    for i in range(1, 4000):
        R = mpf(i)/400; d = data(M, 1-R/2560)
        if prev is not None and (prev.n-mpf('0.6'))*(d.n-mpf('0.6')) < 0:
            e = find_p(M, lambda x: data(M, 1-x).n-mpf('0.6'), prev.eps, d.eps, 100); dd = data(M, 1-e)
            print(f"n=0.6 at R={ns(dd.R,5)}: t2v={ns(dd.t2v,5)} T={ns(dd.T,5)} c(h,lambda)={ns(c1pt(M,dd.p,dd.h,dd.lam),5)}  T6(ref)-T={ns(T6(M,dd.p,dd.E,dd.y,dd.p,dd.h,mp.sqrt(dd.p)*dd.lam,0)[0]-dd.T,5)}")
        prev = d
elif item == 'kappa':   # c3.tex:297 : U1 exceeds T for kappa=0.4 (a=3) and kappa=1 (a=4), b=40960 (manuscript: reduced model; here exact model)
    for a, rho, kaps in [(3, '0.5', ['0.2042', '0.25', '0.3', '0.32', '0.35', '0.4']), (4, '0.6', ['0.25', '0.35', '0.5', '0.56', '0.6', '0.8', '1'])]:
        for nt in ['T0', '0.9']:
            M, d = near_point(a, rho, 40960, nt)
            row = []
            for k in kaps:
                r = Pair(M, d, d.p-mpf(k)*d.eps).sup_box(-1); row.append(f"{k}:{ns(r[0]-d.T,3)}")
            print(f"a={a} rho={rho} b=40960 n={ns(d.n,4)}: U1(kappa)-T: " + '  '.join(row))
elif item == 'G':       # c2.tex:636 : sup_{c>=1/4} G > 0 for R of order 10, n near 1, with T_lim >= -3/R
    mp.mp.dps = 30
    for a in (3, 5, 20):
        w = (a-1)*ua(a)
        for n in ['1', '0.98', '0.9']:
            n = mpf(n); zn = n+1/n; out = []
            for R in [4, 5, 6, 7, 8, 10, 12, 15, 20, 30]:
                R = mpf(R); Tl = mp.log(R)/2 - mpf(1)/2 - 1/(2*n*n) - mp.log(n) - w/4
                Psi = lambda r: 1-mp.exp(-2*r)+2*r*mp.exp(-r)
                G = lambda c: mp.log(1-c*c)/2 + w/2*c*c/(1+c*c) - mp.log(1-mp.exp(-2*(1-c)*R))/2 + zn**2*mp.exp(-(1-c)*R)*(1-mp.exp(-(1-c)*R))/Psi((1-c)*R)
                sup = max(G(mpf(1)/4 + (mpf(3)/4)*mpf(i)/2001) for i in range(2001))
                out.append(f"R={ns(R,3)}:Tlim*R={ns(Tl*R,3)},supG={ns(sup,3)}")
            print(f"a={a} n={ns(n,3)}: " + ' | '.join(out))
elif item == 'c3c':     # c3.tex:695 : (5,0.1), b=40960, n=0.85, kappa=-0.2: "the supremum itself is about -0.0124"
    M, d = near_point(5, '0.1', 40960, '0.85')
    r = Pair(M, d, d.p-d.eps/5).sup_box(-1); u0 = U0_at(M, d, d.p-d.eps/5)
    w = 4*ua(5); nu = mpf('1.4'); coef = nu*(1-2*w/5)**2/(2*mpf('0.1')*ua(5)/mpf('0.9'))
    print(f"(5,0.1,40960) n={ns(d.n,4)} R={ns(d.R,5)} eps={ns(d.eps,5)}: U1-type sup - T = {ns(r[0]-d.T,5)} ; U0-type sup - T = {ns(u0[0]-d.T,5)} ; psi(-0.2)={ns(mp.log(mpf('1.4'))/2-mpf(1)/5+w/25,5)} ; nu(1+2w kappa)^2/(2 rho t_a^2)={ns(coef,4)} ; psi+eps*coef={ns(mp.log(mpf('1.4'))/2-mpf(1)/5+w/25+d.eps*coef,4)}")
elif item == 'l1max':   # intro.tex:89 : (4,0.95,40), n~0.95, L1 ~ +0.096
    mp.mp.dps = 50; M = Model(4, '0.95', 40)
    for nt in ['0.95', '0.96', '0.98', '0.999']:
        lo, hi = mpf('0.04347'), mpf('0.04691')
        e = find_p(M, lambda x: data(M, 1-x).n-mpf(nt), lo, hi, 100); d = data(M, 1-e)
        best = max((L1(M, d, sg*mpf(i)/1000*d.p), sg*mpf(i)/1000) for i in range(1, 1000) for sg in (1, -1))
        print(f"(4,0.95,40) n={nt}: R={ns(d.R,4)} T={ns(d.T,3)} max L1 = {ns(best[0],5)} at q/p={ns(best[1],4)}")
