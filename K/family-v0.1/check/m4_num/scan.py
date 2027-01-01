# Direct test of (C0)-(C3) of [E] at one point of the near branch, with comparison to the limits of the manuscript.
# usage: scan.py a rho b point [grid]    point = T0 | T0+ (T=1e-4) | n<value> (e.g. n0.95) | f<frac> (n = n_T + frac*(1-n_T))
import sys, time
from core import *
from c3 import *
t00 = time.time()
a = int(sys.argv[1]); rho = mpf(sys.argv[2]); b = int(float(sys.argv[3])); pt = sys.argv[4]
grid = sys.argv[5] if len(sys.argv) > 5 else 'std'
import os
PARTS = os.environ.get('PARTS', 'C1,C2,C3').split(',')
KAP = os.environ.get('KAP')   # override: k1 = p - KAP*eps, k2 = p + KAP*eps (the table of assembly.tex uses 0.2)
mp.mp.dps = 40
M = Model(a, rho, b); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho))
# locate the near branch: n(eps)=1 near eps ~ t_a sqrt(rho/b); then T=0 below it
g = ta*mp.sqrt(rho/b)
e1 = find_p(M, lambda e: data(M, 1-e).n - 1, g/3, 3*g, 80)
e = e1
while data(M, 1-e).T > 0: e *= mpf('0.97')
eT = find_p(M, lambda x: data(M, 1-x).T, e, e/mpf('0.97'), 100)
nT = data(M, 1-eT).n
if pt == 'T0': eps = eT
elif pt == 'T0+': eps = find_p(M, lambda x: data(M, 1-x).T - mpf('1e-4'), eT, e1, 100)
else:
    nt = mpf(pt[1:]) if pt[0] == 'n' else nT + mpf(pt[1:])*(1-nT)
    eps = find_p(M, lambda x: data(M, 1-x).n - nt, eT, e1*mpf('1.0000001'), 100)
p = 1 - eps
dps = set_dps_for(b, p); p = mpf(p); eps = 1-p
M = Model(a, rho, b); d = data(M, p); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho))
n = d.n; R = d.R; zn = n + 1/n
out = {}
ns = lambda x, k=5: mp.nstr(x, k)
print(f"## a={a} rho={ns(rho,4)} b={b} point={pt}: eps={ns(eps,10)} R={ns(R,6)} n={ns(n,6)} T={ns(d.T,6)} dps={dps}")
# ---- C0
st = sigma_tau(M, d)
Tinf = mp.log(R)/2 - mpf(1)/2 - 1/(2*n*n) - mp.log(n) - w/4
print(f"C0: T={ns(d.T,6)} b0={ns(d.b0)} t2v={ns(d.t2v,6)} (w={ns(w,6)}) n={ns(n,6)}  eps*sigma_tau={ns(eps*st,6)} (limit -rho t_a={ns(-rho*ta,6)})  (T-T_inf)R={ns((d.T-Tinf)*R,4)}  c(h,lam)={ns(c1pt(M,p,d.h,d.lam),3)}")
c0ok = (d.b0 > 0) and (st < 0) and (d.t2v < 1) and (n < 1) and (d.T > 0 or pt == 'T0')
best1=(mpf(-1),0,0); bestv=(mpf(-1),0); fail1=fail2=0; c3ok=None
if 'C1' in PARTS:
    # ---- C1
    rs = [mpf(i)/60 for i in range(1, 60)] + [1-mpf(10)**-j for j in range(2, 9)] + [mpf(10)**-j for j in (2, 3, 4)]
    if grid == 'fine': rs += [mpf(i)/600 for i in range(1, 600)] + [1 - mpf(10)**-j*k for j in range(2,8) for k in (2,3,5,7)]
    best1 = None; fail1 = 0
    for r in rs:
        for sg in (1, -1):
            q = sg*r*p
            try: v = L1(M, d, q)
            except ZeroDivisionError: fail1 += 1; continue
            if best1 is None or v/q**2 > best1[0]: best1 = (v/q**2, sg*r, v)
    def g0(r):
        D1=1-r**a+(a-1)*r**(a-2)*(1-r**2); D2=1-r**(2*a)+(a-1)*r**(a-2)*(1-r**2)-r**(2*a-2)*(1-r**2)
        return 1-D1/D2
    E0 = (1+w)/mp.sqrt(a*u_); rr = 1-mpf(10)**-10
    Qlim = mp.log((1-rr**2)/(1-rr**(2*a-2)))/2 + E0**2*g0(rr)
    print(f"C1: max L1/q^2 = {ns(best1[0],6)} at q/p={ns(best1[1],8)} (L1={ns(best1[2],4)}); limit Q_a^E0(1)={ns(Qlim,6)}; unmeasured={fail1}; npts={2*len(rs)}")
if 'C2' in PARTS:
    # ---- C2
    Psi = lambda r: 1-mp.exp(-2*r)+2*r*mp.exp(-r)
    Dr = lambda r: mp.exp(-r)*(1-mp.exp(-r))/Psi(r)
    def G(c):
        r = (1-c)*R
        return mp.log(1-c*c)/2 + w/2*c*c/(1+c*c) - mp.log(1-mp.exp(-2*r))/2 + zn**2*Dr(r)
    cs = [sg*mpf(i)/40 for i in range(1, 40) for sg in (1, -1)] + [sg*mpf(10)**-j for j in (2, 3) for sg in (1, -1)]
    cs += [-(1-mpf(10)**-j) for j in (2, 3, 4, 6)]
    nl = 40 if grid != 'fine' else 160
    cs += [1 - mp.exp(mp.log(mpf(10)**-5) + (mp.log(min(R/45, mpf(60))) - mp.log(mpf(10)**-5))*i/nl)/R for i in range(nl+1)]
    if grid == 'fine': cs += [sg*mpf(i)/400 for i in range(1, 400) for sg in (1, -1)]
    base = L2base(M, d); best2 = None; bestv = None; fail2 = 0; dev = []; devp = []
    for c in cs:
        try: v = L2(M, d, p + eps*c, base)
        except (ZeroDivisionError, ValueError): fail2 += 1; continue
        if best2 is None or v/c**2 > best2[0]: best2 = (v/c**2, c, v)
        if bestv is None or v > bestv[0]: bestv = (v, c)
        Gc = G(c); dev.append(abs(v-Gc)*R); devp.append((v-Gc)*R)
    om = 1/(4*n*n) + mp.log(n) - n*n/4
    vend = L2(M, d, p + eps*(1-mpf(10)**-12/R), base)
    v0 = L2(M, d, p + eps*mpf(10)**-6, base)/mpf(10)**-12
    print(f"C2: max L2/c^2 = {ns(best2[0],6)} at c={ns(best2[1],8)} [r={ns((1-best2[1])*R,4)}]; max L2={ns(bestv[0],4)} at c={ns(bestv[1],6)}; L2(c->1)={ns(vend,7)} vs -omega(n)-T={ns(-om-d.T,7)}; L2/c^2(c->0)={ns(v0,7)} vs -(1-w)/2={ns(-(1-w)/2,7)}; R*sup|L2-G|={ns(max(dev),4)} R*sup(L2-G)={ns(max(devp),4)}; unmeasured={fail2}; npts={len(cs)}")
# ---- C3
ka = min(mpf(1)/4, (1-w)/(2*w)); k2f = mpf(1)/5
if KAP: ka = mpf(KAP); k2f = mpf(KAP)
psi = lambda k: mp.log(1-2*k)/2 + k + w*k*k
if 'C3' in PARTS:
    res3 = {}
    try:
        s1 = Pair(M, d, p - ka*eps); b1 = s1.sup_box(-1); s2 = Pair(M, d, p + eps*k2f); b2 = s2.sup_box(+1)
        H1 = -s1.Qm.copy(); H1[0,0] += 1/(2*d.B); H2 = -s2.Qm.copy(); H2[0,0] += 1/(2*d.B)
        cert = max(max(mp.eigsy(H1, eigvals_only=True)), max(mp.eigsy(H2, eigvals_only=True)))
        U1 = b1[0]-d.T; U2 = b2[0]-d.T
        print(f"C3: U1-T={ns(U1,6)} (psi(-kappa_a)={ns(psi(-ka),6)}, kappa_a={ns(ka,5)}) active{b1[2]};  U2-T={ns(U2,6)} (psi(1/5)={ns(psi(k2f),6)}) active{b2[2]}; concavity cert (max eig, <0 means global on mu>=2sqrt v): {ns(cert,3)}")
        kaps = [-ka*i/8 for i in range(8, 0, -1)] + [-mpf(10)**-3, mpf(10)**-3] + [mpf(i)/40 for i in range(1, 9)]
        worst = None; start = None; infos = set(); dd = []
        for kap in kaps:
            v, x, th, info = U0_at(M, d, p + kap*eps)
            infos.add(info); val = v - d.T
            if worst is None or val/kap**2 > worst[0]: worst = (val/kap**2, kap, val)
            dd.append((val - psi(kap))/eps)
        v0_, _, th0, info0 = U0_at(M, d, p)
        print(f"    U0: max over kappa grid of (sup-T)/kappa^2 = {ns(worst[0],6)} at kappa={ns(worst[1],4)} (sup-T={ns(worst[2],4)}); at kappa=0: sup-T={ns(v0_-d.T,3)}; psi''(0)/2={ns(-(1-w),5)}; (Psi_ex-psi)/eps in [{ns(min(dd),4)},{ns(max(dd),4)}]; cases={sorted(infos)}")
        c3ok = (U1 <= 0) and (U2 <= 0) and (worst[0] <= 0)
    except Exception as ex:
        print("C3: NOT MEASURED:", type(ex).__name__, ex); c3ok = None
c1ok = best1[0] <= 0; c2ok = bestv[0] <= 0
print(f"VERDICT a={a} rho={ns(rho,4)} b={b} pt={pt} n={ns(n,4)} R={ns(R,5)} T={ns(d.T,4)}: parts={PARTS} C0={c0ok} C1={c1ok} C2={c2ok} C3={c3ok} unmeasured(C1,C2)=({fail1},{fail2}) time={time.time()-t00:.1f}s")
