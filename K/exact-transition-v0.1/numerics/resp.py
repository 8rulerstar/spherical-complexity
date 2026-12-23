"""자료를 (C, l) 로 옮겼을 때 이웃 수의 지수(조건부 1차 모멘트 R, z = m 에서)의 1차 변화가 TAP 값 F = l + Phi(C) 의 변화와 같은지.
cover_pl.PL 의 특징 벡터로 직접 조건화한다. 자료의 값: D0, 고정점 방정식 g_i = -(A(C) M)_i (u 에 수직인 span 방향), l. 나머지 D2 는 그 조건부 기대값(+ 임의의 이동)."""
import sys, json, numpy as np, torch, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from upper2 import *; from cover_pl import PL
from rsb1 import MODS, Mod, M
def phi(c, k, l, mu, X, S):
    c, k, l = map(torch.tensor, (c, k.astype(float), l)); K0 = lambda X: (c*(l**2*X[0]**k+2*l*k*X[0]**(k-1)*X[1]+k*(k-1)*X[0]**(k-2)*X[1]**2+k*X[0]**(k-1)*X[2])).sum(); S = torch.tensor(np.r_[1., S])
    f = lambda X: .5*torch.log(torch.abs((S[0]-X[0])*(S[2]-X[2])-(S[1]-X[1])**2))+.5*(K0(S)-K0(X)-(grad(K0)(X)*(S-X)).sum()); X = torch.tensor(X); return float(f(X))-mu*float(S[1]), grad(f)(X).numpy()
def val(co, E, q, t, dX, dl, rnd=None, eps=0., full=False):
    c, k, A1, y, mu = model(co, E); K = len(c); t = t.copy(); r0, s0, rh, sg, tau, r = t[K:]; X = np.array([r, rh, sg])+dX; t2 = t.copy(); t2[K+2], t2[K+3], t2[K+5] = X[1], X[2], X[0]; s = PL(co, E, q, t2, 2); f = s.f; I = np.eye(4); u, m, nu = I[0], s.m, s.nu; l = t[:K]
    on = lambda R, i: (lambda Z: (Z.__setitem__((slice(None), f.sl[i]), R[:, f.sl[i]]), Z)[1])(np.zeros_like(R)); lk = np.zeros(f.n)
    for i in range(K): lk[f.sl[i]] = l[i]
    p, g = phi(c, k, l, mu, X, [r0, s0]); A = np.array([[2*g[0], g[1]], [g[1], 2*g[2]]]); Mp = np.stack([m-q*u, nu-tau*u]); tg = -A@Mp; l0 = (y*(l*q**k+k*q**(k-1.)*tau)).sum()
    rows = [on(f.d(u[None]), i)[0] for i in range(K)]+[f.d(u[None], [I[j]])[0] for j in (1, 2, 3)]; v = list(y)+[0]*3
    for j in (1, 2, 3): rows += [(lk*f.d(m[None], [I[j]])+f.d(m[None], [nu, I[j]]))[0], f.d(m[None], [I[j]])[0]]; v += [tg[0, j], tg[1, j]]
    rows.append((lk*f.d(m[None])+f.d(m[None], [nu]))[0]); base = phi(c, k, l, mu, np.array([r, rh, sg]), [r0, s0])[0]; v.append(val.l1+dl); D = np.array(rows); s.a = np.linalg.pinv(D, rcond=1e-13)@np.array(v)
    if rnd is not None: P = s.B.T@(s.B@rnd); s.a = s.a+eps*(P-np.linalg.pinv(D, rcond=1e-13)@(D@P))
    if full: return s
    return s.R(np.array([[q, m[1], m[2]]]))[0], p+val.l1+dl
if __name__ == '__main__':
    ST = dict(B='modelB/start.json', D='general/m/k12_55_12/start.json', C='general/m/k20_56_14/start.json')
    for nm in sys.argv[1]:
        co, Ec, q0 = MODS[nm]; f = {a: float(b) for a, b in co.items()}; d = json.load(open(ST[nm])); q, E = d['q'], d['E']; t, res, G0 = stat(f, E, q, torch.tensor(d['t'])); t = t.numpy(); _, out = run(f, E, q, d['t']); c, k, A1, y, mu = model(f, E); K = len(c); r0, s0, rh, sg, tau, r = t[K:]
        val.l1 = out['S 고정']['TAP']-phi(c, k, t[:K], mu, np.array([r, rh, sg]), [r0, s0])[0]; R0, F0 = val(f, E, q, t, np.zeros(3), 0.); print(nm, 'R(기준) %.2e' % R0, flush=True)
        sc = np.array([r-q*q, rh-q*tau, sg-tau**2]); sc = np.abs(sc)
        for a in range(4):
            h = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-3; dX = np.zeros(3); dl = 0.
            if a < 3: dX[a] = h*sc[a]*.1
            else: dl = h
            u1, u2 = val(f, E, q, t, dX, dl), val(f, E, q, t, -dX, -dl); st = dX[a] if a < 3 else dl; print('  방향 %s: dR %.8f  dF %.8f' % (['r', 'rho', 'sig', 'l'][a], (u1[0]-u2[0])/2/st, (u1[1]-u2[1])/2/st), flush=True)
        g = np.random.default_rng(0); n = PL(f, E, q, t, 2).f.n
        for _ in range(3): z = g.normal(size=n); e = 1e-3; a, b = val(f, E, q, t, np.zeros(3), 0., z, e)[0], val(f, E, q, t, np.zeros(3), 0., z, -e)[0]; print('  나머지 D2 의 임의 이동: 1차 %.1e 2차 %.2e' % ((a-b)/2/e, (a+b-2*R0)/e/e), flush=True)
