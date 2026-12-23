# modelB/mk.py 가 ../certpl_peak.py 에서 만든 사본. 직접 고치지 말 것
"""봉우리 q0 = q*(E) 에 심은 고정점의 상수 (E0-d <= E <= E0+d, 테일러 모형). 미지수 (X, r, q0) 9개, 방정식 dG/dX = dG/dr = dG/dq0 = 0, 게이지 lam_2 고정.
certpl_E.py 의 식을 그대로 쓰고 q0 만 TM 으로 바꾼다. 추가로: 8x8 (X,r) 헤시안의 비퇴화 (H6), G*(E) = G(X*(E)), dG*/dE (포락: X, q0 를 고정한 E 미분).
사용: certpl_peak.py E0분자 분모 d분자 분모 출력.npz"""
import sys, time, numpy as np, mpmath as mp
import mdl, certpl_E as T, certpl_const as C
from certpl_E import TM, iv, Q, Jet, mid, lo, hi, model, N, rg
g9 = lambda x, M, lam2: G0([Jet.var(x[i], i, 9) for i in range(9)][:8], lam2, Jet.var(x[8], 8, 9), M)
G0 = C.G
def solve9(M, lam2, x):
    for _ in range(40):
        J = g9([iv.mpf(a) for a in x], M, lam2); H = mp.matrix(9, 9); g = mp.matrix(9, 1)
        for i in range(9):
            g[i] = mid(J.g[i])
            for j in range(9): H[i, j] = mid(J.h[i][j])
        dx = mp.lu_solve(H, -g); x = [a+b for a, b in zip(x, dx)]
        if max(abs(t) for t in dx) < mp.mpf(10)**-44: break
    return x, H
def peak(e0, d, qs=mdl.QS):
    TM.D = Q(*d)*iv.mpf([-1, 1]); E0 = Q(*e0); t = C.start(e0[0]/e0[1], qs); lam2 = iv.mpf(float(t[0])); h = mp.mpf(10)**-6; nodes = range(-3, 4); x = [mp.mpf(float(a)) for a in t[1:]]+[mp.mpf(qs)]; P = []
    for n in nodes:
        x, H = solve9(model(E0+iv.mpf(n*h)), lam2, x); P.append(x)
        if n == 0: H0 = H
    Vi = mp.matrix([[mp.mpf(n)**i for i in range(7)] for n in nodes])**-1; p = [[sum(Vi[i, m]*P[m][a] for m in range(7))/h**i for i in range(N+1)] for a in range(9)]
    T.setup(); Y = H0**-1; M = model(TM([E0, iv.mpf(1)])); X0 = [TM([iv.mpf(a) for a in c]) for c in p]; f0 = [g.rng() for g in g9(X0, M, lam2).g]; s0 = [sum(iv.mpf(Y[i, j])*f0[j] for j in range(9)) for i in range(9)]
    r = [2*max(abs(lo(s)), abs(hi(s)))+mp.mpf(10)**-40 for s in s0]; done = False
    for it in range(12):
        R = [iv.mpf([-a, a]) for a in r]; X = [TM(x_.c, x_.R+b) for x_, b in zip(X0, R)]; J = g9(X, M, lam2); ok = True; nrm = 0; nr = []
        for i in range(9):
            row = [rg(iv.mpf(int(i == k))-sum((J.h[j][k]*iv.mpf(Y[i, j]) for j in range(9)), iv.mpf(0))) for k in range(9)]; K = -s0[i]+sum(row[k]*R[k] for k in range(9)); m = max(abs(lo(K)), abs(hi(K))); nr.append(m); ok &= m < r[i]; nrm = max(nrm, sum(max(abs(lo(a)), abs(hi(a))) for a in row))
        if ok: done = True; break
        r = [max(a, b)*mp.mpf('1.5') for a, b in zip(r, nr)]
    assert done and nrm < 1, ('9변수 크라프치크 실패', float(nrm))
    Y8 = mp.matrix(8, 8)
    for i in range(8):
        for j in range(8): Y8[i, j] = H0[i, j]
    Y8 = Y8**-1; n8 = max(sum(max(abs(lo(a)), abs(hi(a))) for a in [rg(iv.mpf(int(i == k))-sum((J.h[j][k]*iv.mpf(Y8[i, j]) for j in range(8)), iv.mpf(0))) for k in range(8)]) for i in range(8)); assert n8 < 1, ('(H6) 실패', float(n8))
    c, A, y, mu = M; q = X[8]; l = {2: lam2, 3: X[0], C.K3: X[1]}; lin = -X[2]*mu+sum((l[k]*(q**k-1)+X[6]*(k*q**(k-1)))*y[k] for k in c); base = sum(y[k]*y[k]/(2*c[k]) for k in c)
    Gs = J.v+base+Q(1, 2); dG = (lin+2*base)/TM([E0, iv.mpf(1)])   # y, mu 는 E 에 일차
    keep = C.start, C.krawczyk, C.solve_mp, C.Q; C.start = lambda *a: t; C.solve_mp = lambda f, x, n=30: (None, None); C.krawczyk = lambda f, x, H: (True, X[:8], nrm); seq = [TM([E0, iv.mpf(1)]), q]; C.Q = lambda a, b=1: seq.pop(0) if seq else Q(a, b)
    try: o = C.constants(e0[0], e0[1], 1, 2)
    finally: C.start, C.krawczyk, C.solve_mp, C.Q = keep
    o['info'].update(kraw=nrm, k8=n8, rr=max(r), Gs=Gs, dG=dG); o['q'] = q; o['X9'] = X; return o
f_ = lambda v, n=8: '[%s, %s]' % (mp.nstr(lo(rg(v)), n), mp.nstr(hi(rg(v)), n))
def make(e0, d, out):
    o = peak(e0, d); i = o['info']; ends = [TM(i['Gs'].c, i['Gs'].R) for _ in (0, 1)]; ge = []
    for s in (-1, 1):
        v = iv.mpf(0)
        for a in i['Gs'].c[::-1]: v = v*(Q(*d)*s)+a
        ge.append(v+i['Gs'].R)
    o['line'] = 'E0 %d/%d d %d/%d q0 = q*(E) %s: 크라프치크9 %s, (H6) %s, 나머지 %s | s <= %s | det Delta %s det C %s (H3) det %s | G*(아래 끝) %s G*(위 끝) %s dG*/dE %s' % (*e0, *d, f_(o['q'], 9), mp.nstr(i['kraw'], 3), mp.nstr(i['k8'], 3), mp.nstr(i['rr'], 3), mp.nstr(i['s'], 6), f_(i['detDelta'], 6), f_(i['detC'], 6), f_(i['H3'], 6), f_(ge[0], 5), f_(ge[1], 5), f_(i['dG'], 6)); assert lo(rg(i['dG'])) > 0
    dd = T.packE(o, e0, d, (1, 1)); dd['q0'] = float(mid(o['q'].c[0])); np.savez(out, **dd); return o, ge
if __name__ == '__main__': t0 = time.time(); a = list(map(int, sys.argv[1:5])); print(make(a[:2], a[2:4], sys.argv[5])[0]['line'], '%.0fs' % (time.time()-t0))
