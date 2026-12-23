"""q0 에 심은 고정점으로 다른 겹침 q' 의 이웃을 누르기: S(q0,q') = sup_z R_pl(q0; q', z).
4차원 틀 (u, m, nu, e) 안의 가우스 다항식을 단항식 특징 벡터로 나타내 조건화를 사영으로 계산한다(plant.py 와 독립인 구현).
사용: cover_pl.py 모형 [q0 ...]   E 는 모형 파일의 값. q0 가 없으면 s(q0) 을 훑고 덮는 범위를 찾는다."""
import sys, time, itertools, json, numpy as np, torch
from math import factorial, prod
from conv import solve, Kp
from exist_sim import stat, model
class Feat:
    def __init__(s, c, k):
        s.c, s.k = c, k; s.a = [np.array([a for a in itertools.product(range(j+1), repeat=4) if sum(a) == j]) for j in k]; s.w = [np.sqrt(cc)*np.array([np.sqrt(factorial(j)/prod(factorial(int(t)) for t in a)) for a in A]) for cc, j, A in zip(c, k, s.a)]
        o = np.cumsum([0]+[len(A) for A in s.a]); s.sl = [slice(o[i], o[i+1]) for i in range(len(k))]; s.n = o[-1]
    def d(s, x, dirs=()):
        """x: (B,4), dirs: 방향 벡터들. 차수별 특징 (B, F) (전체 F 에 붙여 놓음)."""
        out = np.zeros((len(x), s.n)); kmax = max(s.k); P = np.ones((kmax+1, len(x), 4))
        for i in range(1, kmax+1): P[i] = P[i-1]*x
        for A, w, sl in zip(s.a, s.w, s.sl):
            terms = [(np.ones(len(A)), A)]
            for D in dirs: terms = [(co*D[j]*B[:, j], np.maximum(B-np.eye(4, dtype=int)[j], 0)) for co, B in terms for j in range(4) if D[j] != 0]
            out[:, sl] = sum(co*P[B[:, 0], :, 0].T*P[B[:, 1], :, 1].T*P[B[:, 2], :, 2].T*P[B[:, 3], :, 3].T for co, B in terms)*w if terms else 0
        return out
class PL:
    def __init__(s, co, E, q0, t, lev=2, D11=None):   # D11: G 의 정류점이 아닌 고정점을 심을 때의 Delta_11 (없으면 1-r)
        c, k, A, y, mu = model(co, E); s.c, s.k, s.A, s.y, s.mu, s.q0 = c, k, A, y, mu, q0; K = len(c); f = s.f = Feat(c, k); I = np.eye(4); on = lambda R, i: (lambda Z: (Z.__setitem__((slice(None), f.sl[i]), R[:, f.sl[i]]), Z)[1])(np.zeros_like(R))
        l = t[:K]; r0, s0, rh, sg, tau, r = t[K:]; De = np.array([[1-r if D11 is None else D11, r0-rh], [r0-rh, s0-sg]]); C = np.array([[r-q0*q0, rh-q0*tau], [rh-q0*tau, sg-tau**2]]); L = np.linalg.cholesky(C); u = I[0]; m = np.r_[q0, L[0], 0]; nu = np.r_[tau, L[1], 0]; s.m, s.nu, s.l, s.De, s.C = m, nu, l, De, C
        U, M_ = u[None], m[None]; lk = np.zeros(f.n)
        for i in range(K): lk[f.sl[i]] = l[i]
        D0 = np.r_[[on(f.d(U), i)[0] for i in range(K)], [f.d(U, [I[j]])[0] for j in range(1, 4)]]; v0 = np.r_[y, 0, 0, 0]
        g1 = np.array([(lk*f.d(M_, [I[j]])+f.d(M_, [nu, I[j]]))[0] for j in range(4)]); g2 = np.array([f.d(M_, [I[j]])[0] for j in range(4)])
        D2 = [on(R, i)[0] for i in range(K) for R in [f.d(M_)]+[f.d(X, dd+[I[j]]) for j in range(3) for X, dd in ((U, []), (M_, []), (M_, [nu]))]]
        bas = lambda R: (lambda V, S: V[S > 1e-9*S[0]])(*np.linalg.svd(R/np.maximum(np.linalg.norm(R, axis=1), 1e-300)[:, None], full_matrices=False)[:0:-1])
        a = np.linalg.pinv(D0)@v0; B0 = bas(D0); x = De@np.linalg.solve(C, np.stack([m-q0*u, nu-tau*u])); Psi = x[0]@g1+x[1]@g2; s.a = a+(Psi-B0.T@(B0@Psi) if lev else 0); s.B = B0 if lev == 0 else bas(np.r_[D0, g1, g2] if lev == 1 else np.r_[D0, g1, g2, D2])
        s.lev = lev; X = np.array([[r, rh], [rh, sg]]); V = [np.array([[a_, 1], [1, 0.]]) for a_ in l]; kc = k*c
        lam = lambda x_, p1, p2, z: [np.array([[x_**(j-1.), (j-1)*x_**(j-2.)*p2], [(j-1)*x_**(j-2.)*p1, (j-1)*((j-2)*x_**(j-3.)*p1*p2 if j > 2 else 0)+(j-1)*x_**(j-2.)*z]]) for j in k]
        g = sum(kk*v_@np.array([q0**(j-1.), (j-1)*q0**(j-2.)*tau]) for kk, v_, j in zip(kc, V, k)); s.Pp = np.block([[np.array([[A]]), g[None]], [g[:, None], sum(kk*v_@L_@v_.T for kk, v_, L_ in zip(kc, V, lam(r, rh, rh, sg)))]]); s.V = V; s.kc = kc; s.base = (y**2/(2*c)).sum()
    def R(s, v3):
        """v3: (B,3) = (q', z1, z2)."""
        f, K = s.f, len(s.c); R2 = (v3**2).sum(1); ok = R2 < .9985; out = np.full(len(v3), -1e3); v3 = v3[ok]; R2 = R2[ok]
        if len(v3) == 0: return out
        v = np.c_[v3, np.sqrt(1-R2)]; F0 = f.d(v); Z = np.zeros((len(v), K+3, f.n)); tv = np.zeros((len(v), K+3))   # 오일러 관계 때문에 F_k(v) 하나(첫 차수)를 뺀다
        for i in range(1, K): Z[:, i-1, f.sl[i]] = F0[:, f.sl[i]]; tv[:, i-1] = s.y[i]
        for j in range(4): Z[:, K-1+j] = f.d(v, [np.eye(4)[j]]); tv[:, K-1+j] = s.mu*v[:, j]
        W = Z-(Z@s.B.T)@s.B; J = W@W.transpose(0, 2, 1); res = tv-Z@s.a; val = -.5*(res*np.linalg.solve(J, res[:, :, None])[:, :, 0]).sum(1)
        q, m, n = v[:, 0], v@s.m, v@s.nu; cx = [sum(kk*q**(j-1.) for kk, j in zip(s.kc, s.k))]+[sum(kk*(V[a, 0]*m**(j-1.)+V[a, 1]*(j-1)*(m**(j-2.) if j > 2 else 1.)*n) for kk, V, j in zip(s.kc, s.V, s.k)) for a in (0, 1)]; cx = np.stack(cx, 1)
        V2 = s.A-(cx*np.linalg.solve(s.Pp, cx.T).T).sum(1) if s.lev else s.A-cx[:, 0]**2/s.A; out[ok] = .5*np.log(1-R2)-.5*np.log(V2/s.A)+val+s.base; return out
    def sup(s, q, ng=21):
        Rm = np.sqrt(1-q*q); g = np.linspace(-.995, .995, ng)*Rm; P = np.array([(q, a, b) for a in g for b in g if a*a+b*b < (.997*Rm)**2]); val = s.R(P); o = np.argsort(-val); top = []
        for i in o:
            if all(np.hypot(*(P[i, 1:]-P[j, 1:])) > 2.5*(g[1]-g[0]) for j in top): top.append(i)
            if len(top) == 4: break
        best = (-1e9, None); cen = P[top]; cv = val[top]; st = np.array([(0, a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)], float); h = np.full(len(top), (g[1]-g[0])/2)
        for it in range(45):
            Q = (cen[:, None]+st[None]*h[:, None, None]).reshape(-1, 3); vv = s.R(Q).reshape(len(cen), 9); j = vv.argmax(1); mv = vv.max(1) > cv+1e-16; cen = np.where(mv[:, None], Q.reshape(len(cen), 9, 3)[np.arange(len(cen)), j], cen); cv = np.maximum(cv, vv.max(1)); h = np.where(mv, h, h*.4)
            if h.max() < 1e-7: break
        i = cv.argmax(); return cv[i], cen[i]
def base(nm):
    d = json.load(open('lowerX_%s.json' % nm)); o = solve(nm); D, X, U = o['De'], o['Xs'], o['U']; return {int(a): b for a, b in d['co'].items()}, d['E'], o['q'], torch.tensor(np.r_[o['l'], X[0, 1]+D[0, 1], X[1, 1]+D[1, 1], X[0, 1], X[1, 1], U[0, 1]/o['q'], X[0, 0]]), o['G']
def stab(co, E, q, t):
    c, k, A, y, mu = model(co, E); K = len(c); l = t[:K]; r0, s0, rh, sg, tau, r = t[K:]; De = np.array([[1-r, r0-rh], [r0-rh, s0-sg]]); X = np.array([[r, rh], [rh, sg]]); f = lambda Y: Kp(c, k, l, Y); bs = [np.array([[1, 0], [0, 0.]]), np.array([[0, 1], [1, 0.]]), np.array([[0, 0], [0, 1.]])]
    return max(abs(np.linalg.eigvals(np.array([[(De@(f(X+1e-6*b)-f(X-1e-6*b))@De/2e-6)[i, j] for b in bs] for i, j in ((0, 0), (0, 1), (1, 1))])))), np.linalg.eigvalsh(X-np.outer([q, tau], [q, tau]))[0], np.linalg.det(De)
def cont(co, E, q0, t0, qs):
    """q0 의 정류점에서 qs 까지 이어 가기."""
    out = {}
    for sgn in (1, -1):
        t, q = t0, q0
        for q1 in sorted([x for x in qs if (x-q0)*sgn >= 0], key=lambda x: abs(x-q0)):
            for w in np.linspace(q, q1, max(2, int(abs(q1-q)/.01)+2))[1:]: t, res, g = stat(co, E, float(w), t)
            q = q1
            if res > 1e-9 or not (0 < float(t[-1]) < 1): break
            s, cm, dt = stab(co, E, q, t.numpy()); out[q1] = (t.numpy().copy(), g, s, cm, dt)
    return out
if __name__ == '__main__':
    nm = sys.argv[1]; t0 = time.time(); co, E, q, t, G = base(nm); p = PL(co, E, q, t.numpy()); p0 = PL(co, E, q, t.numpy(), 0); sv, z = p.sup(q); print('%s E %.4f q0 %.5f G %.6e | R(m)-G %.1e, sup-G %.1e, |z-m| %.1e' % (nm, E, q, G, p.R(p.m[None, :3])[0]-G, sv-G, np.linalg.norm(z-p.m[:3])), flush=True)
    qp = np.round(np.arange(-.98, .99, .02), 3); dl = p0.R(np.c_[qp, 0*qp, 0*qp]); need = qp[(dl >= 0) & (abs(qp) > .05)]; print(' 이차 모멘트 지수 Delta >= 0 인 q (|q|>.05): %s .. %s (%d점)' % (need.min(), need.max(), len(need)), flush=True)
    qs = [float(x) for x in sys.argv[2:]] or list(np.round(np.arange(.1, .8, .05), 3)); S = cont(co, E, q, t, qs); print(' q0: r*, G, s, C최소 |', '; '.join('%.2f: %.3f %.2e %.4f %.0e' % (a, S[a][0][-1], S[a][1], S[a][2], S[a][3]) for a in sorted(S)), flush=True)
    cov = {}
    for a in [q]+sorted((x for x in S if S[x][2] < 1 and S[x][3] > 0 and S[x][4] < 0 and abs(x-q) > .01), key=lambda x: abs(x-q)):
        if time.time()-t0 > 55: print(' 시간 제한으로 q0 %.3f 부터 생략' % a); break
        pp = p if a == q else PL(co, E, a, S[a][0]); v = np.array([pp.sup(b)[0] for b in need]); good = need[v < 0]; cov[a] = good; print(' 심은 q0 %.3f: 음수인 q\' %s | 최댓값 %.2e @%.2f' % (a, '%s..%s (%d점)' % (good.min(), good.max(), len(good)) if len(good) else '없음', v.max(), need[v.argmax()]), flush=True)
    un = sorted(set(need)-set(np.concatenate(list(cov.values())) if cov else [])); print(' 덮이지 않은 q\':', un, '%.0fs' % (time.time()-t0))
