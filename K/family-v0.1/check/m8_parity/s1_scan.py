"""s1: (C1) 독립 훑기. 사용: s1_scan.py a b rho.  [E] 의 정의 (m8lib.L1_def) 만 쓴다.
각 n (T>0, n<1 구간의 분율 f) 에서 q = -p sqrt(1-sg) 를
 (A) 띠: sg = tt p^(b-a), tt = 1e-5 .. 1e5, 십진 자리마다 40점,
 (B) 띠 밖: sg = 1e5 p^(b-a) .. 0.9999 로그 격자 (자리마다 12점) 와 x 고른 격자 150점,
 (C) q > 0: x 고른 격자 40점
에서 계산해 양수 개수와 최댓값을 적는다. 띠의 최댓값은 황금 분할로 다듬는다."""
import sys, time
from m8lib import *
a, b, rho = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
t0 = time.time(); r = find_eps(a, b, rho)
if r is None:
    print(a, b, rho, 'NO_INTERVAL (T>0, n<1, t^2 v<1 인 eps 없음, xx in [.02,4])'); sys.exit()
eT, e1 = r[0], r[1]
for f in ['0', '.02', '.1', '.3', '.5', '.7', '.9', '.98', '.999999']:
    eps = eT + (e1 - eT) * mpf(f); setdps(b, eps); eps = +eps; xi = Xi(a, b, rho); p = 1 - eps; D = data(xi, p)
    P = p ** (b - a); L = lambda sg, sign=-1: L1_def(xi, p, D, sg, sign)
    npos = 0; cnt = 0
    band = []
    for i in range(401):
        tt = mpf(10) ** (mpf(i) / 40 - 5); sg = tt * P
        if sg >= 1: continue
        v_ = L(sg); band.append((v_, tt)); cnt += 1; npos += v_ > 0
    mb, ttb = max(band)
    # golden refine in log tt
    g = (sqrt(mpf(5)) - 1) / 2; lo, hi = log(ttb) - mpf('.06'), log(ttb) + mpf('.06')
    c_, d_ = hi - g * (hi - lo), lo + g * (hi - lo); fc, fd = L(exp(c_) * P), L(exp(d_) * P)
    for _ in range(45):
        if fc > fd: hi, d_, fd = d_, c_, fc; c_ = hi - g * (hi - lo); fc = L(exp(c_) * P)
        else: lo, c_, fc = c_, d_, fd; d_ = lo + g * (hi - lo); fd = L(exp(d_) * P)
    ttm = exp((lo + hi) / 2); mb = max(mb, L(ttm * P))
    out = []
    l0 = log(mpf(10) ** 5 * P) / log(mpf(10))
    k = 0
    while True:
        e_ = l0 + mpf(k) / 12; k += 1
        if e_ >= 0: break
        sg = mpf(10) ** e_; v_ = L(sg); out.append((v_, sg)); cnt += 1; npos += v_ > 0
    for i in range(1, 150):
        x = mpf(i) / 150; sg = 1 - x * x; v_ = L(sg); out.append((v_, sg)); cnt += 1; npos += v_ > 0
    out2 = [o for o in out if o[1] <= mpf('.75')]; mo, sgo = max(out2) if out2 else (mpf('-inf'), mpf(0))
    # sup of L1/q^2 over |q| <= p/2 (negative side), and positive side
    r2 = max(L(1 - (mpf(i) / 150) ** 2) / (p * mpf(i) / 150) ** 2 for i in range(1, 76))
    pos = []
    for i in range(1, 41):
        x = mpf(i) / 41; v_ = L(1 - x * x, +1); pos.append(v_); cnt += 1; npos += v_ > 0
    V = (1 - mpf(rho)) * (a - 1) * p ** (a - 2); t = D['t']; w = V * t * t; em = p * D['b0'] / (b * t)
    pred = -(1 - w) / 4 * em ** 2; tts = 4 * mpf(rho) * t ** 2 * p ** (a - 2) / (1 - w)
    print(a, b, rho, 'f', f, '| n', mp.nstr(D['n'], 6), 'T', mp.nstr(D['T'], 4), 'R', mp.nstr(b * eps, 4), 't2v', mp.nstr(t * t * D['v'], 4), 'P', mp.nstr(P, 3),
          '| pts', cnt, 'POS', int(npos), '| band max', mp.nstr(mb, 8), 'x b^2', mp.nstr(mb * b * b, 6), 'at tt', mp.nstr(ttm, 6), '(tt_*', mp.nstr(tts, 6), ')',
          'pred', mp.nstr(pred, 8), 'ratio', mp.nstr(mb / pred, 6), '| outside (x>=1/2, tt>=1e5) max', mp.nstr(mo, 5), 'at sg', mp.nstr(sgo, 3), '| max L1/q^2 (-p/2<=q<0)', mp.nstr(r2, 5), '| max q>0', mp.nstr(max(pos), 4), '| dps', mp.dps, flush=True)
print('sec', round(time.time() - t0, 1))
