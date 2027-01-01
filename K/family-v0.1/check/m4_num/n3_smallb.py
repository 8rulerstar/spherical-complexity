# Small-b failures quoted in intro.tex:89 and assembly.tex:115. usage: n3_smallb.py a rho b [npts]
# For each n on the near branch (T>0, n<1) report: U1-T at kappa=0.2 and kappa_a, U2-T (kappa=0.2), sup_kappa U0-T,
# max L2 on a c-grid, max L1 on a q-grid, and whether SOME k1<p works for (C3) (min over kappa of max(U1(kappa)-T, sup U0 on [-kappa,0]-T)).
import sys
from core import *
from c3 import *
a = int(sys.argv[1]); rho = mpf(sys.argv[2]); b = int(sys.argv[3]); NP = int(sys.argv[4]) if len(sys.argv) > 4 else 9
mp.mp.dps = 40
M = Model(a, rho, b); u_ = ua(a); w = (a-1)*u_; ta = mp.sqrt(u_/(1-rho)); ka = min(mpf(1)/4, (1-w)/(2*w))
# scan eps for the set {T>0, n<1}; take the component with smallest eps
N = 3000; lo = mp.log(mpf(10)**-2/b); hi = mp.log(mpf(1)/2); es = [mp.exp(lo+(hi-lo)*i/N) for i in range(N+1)]
ok = []
for e in es:
    d = data(M, 1-e); ok.append(d.T > 0 and d.n < 1)
segs = []; i = 0
while i <= N:
    if ok[i]:
        j = i
        while j < N and ok[j+1]: j += 1
        segs.append((es[i], es[j])); i = j+1
    else: i += 1
print(f"## a={a} rho={rho} b={b}: segments of {{T>0,n<1}} in eps: {[(mp.nstr(x,4), mp.nstr(y,4)) for x,y in segs]}")
if not segs: sys.exit()
SEG = int(sys.argv[5]) if len(sys.argv) > 5 else 0
e_lo, e_hi = segs[SEG]
KI = list(range(1, 23)); kgrid = KI
for q in range(NP):
    eps = e_lo + (e_hi-e_lo)*q/(NP-1); p = 1-eps
    set_dps_for(b, p, 60); d = data(M, p); n = d.n
    sig = sigma_tau(M, d)
    def U1(kap):
        r = Pair(M, d, p-kap*eps).sup_box(-1); return r[0]-d.T
    def U2(kap):
        r = Pair(M, d, p+kap*eps).sup_box(+1); return r[0]-d.T
    u0 = {}
    for kap in kgrid + [-k for k in kgrid]:
        try: u0[kap] = U0_at(M, d, p+mpf(kap)/50*eps)[0] - d.T
        except Exception: u0[kap] = None
    u1 = {}
    for kap in kgrid:
        try: u1[kap] = U1(mpf(kap)/50)
        except Exception: u1[kap] = None
    # existence of k1: min over kappa of max(U1(kappa), max_{kappa'<=kappa} U0(-kappa'))
    best = None
    for kap in kgrid:
        if u1[kap] is None: continue
        m0 = max([u0[-k] for k in kgrid if k <= kap and u0[-k] is not None] + [mpf(0)])
        v = max(u1[kap], m0)
        if best is None or v < best[0]: best = (v, kap)
    u0max = max((v, k) for k, v in u0.items() if v is not None)
    # C2 grid, C1 grid
    base = L2base(M, d); l2 = None
    cs = [sg*mpf(i)/40 for i in range(1, 40) for sg in (1,-1)] + [1-mp.exp(mp.log(mpf(10)**-4)+(mp.log(mpf(30))-mp.log(mpf(10)**-4))*i/30)/max(d.R, 31) for i in range(31)]
    for c in cs:
        v = L2(M, d, p+eps*c, base)
        if l2 is None or v > l2[0]: l2 = (v, c)
    l1 = None
    for r in [mpf(i)/50 for i in range(1, 50)] + [1-mpf(10)**-j for j in (3, 5, 7)]:
        for sg in (1, -1):
            v = L1(M, d, sg*r*p)
            if l1 is None or v > l1[0]: l1 = (v, sg*r)
    ns = mp.nstr
    print(f"n={ns(n,4)} R={ns(d.R,4)} T={ns(d.T,3)} t2v={ns(d.t2v,4)} sig<0:{sig<0} | U1-T(k=.2)={ns(u1[10],3)} U1-T(kappa_a)={ns(U1(ka),3)} U2-T(.2)={ns(U2(mpf(1)/5),3)} | max U0-T={ns(u0max[0],3)}@kappa={u0max[1]/50} | min_kappa max(U1,U0)={ns(best[0],3)}@{best[1]/50} | maxL2={ns(l2[0],3)}@c={ns(l2[1],4)} | maxL1={ns(l1[0],3)}@q/p={ns(l1[1],4)}")
