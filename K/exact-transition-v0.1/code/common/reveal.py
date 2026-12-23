"""전형적인 임계점 u 의 이웃 수(겹침 q)의 상한: u 에서의 차수별 값과 기울기, 이어서 중심 m_1, m_2, ... 에서의 값과 기울기를 공개한 뒤의 조건부 1차 모멘트.
모든 공개 벡터는 유한 차원 틀 안에 놓는다. 새 기울기 성분은 서로 직교하는 새 축에 전형적인 길이로 놓는다 (N -> 무한대에서 정확).
m_{i+1} = 현재 조건부 지수를 최대로 하는 v 의 틀 위 사영. 지수는 Sigma 를 뺀 값."""
import sys, numpy as np
sys.path.insert(0, '../21-general-mixture')
from scipy.optimize import minimize
class Rev:
    def __init__(s, co, E, q):
        s.c = {k: float(v) for k, v in co.items()}; s.ks = list(s.c); c = s.c; s.q = q; s.A = A = sum(k*v for k, v in c.items()); B = sum(k*(k-1)*v for k, v in c.items()); b = E/(sum(c.values())+A*A/(B-A)); d = b*A/(B-A)
        s.y = {k: c[k]*(b+k*d) for k in c}; s.mu = sum(k*s.y[k] for k in c); s.base = sum(s.y[k]**2/(2*c[k]) for k in c)
        # 틀: 축 0 = u. u 에서의 기울기 g_k (합 0, 공분산 diag(k c_k) - kc kc^T/A)
        n = len(s.ks); kc = np.array([k*c[k] for k in s.ks]); w, U = np.linalg.eigh(np.diag(kc)-np.outer(kc, kc)/A); keep = w > 1e-12; G = U[:, keep]*np.sqrt(w[keep])
        s.dim = 1+keep.sum(); s.pts = [np.eye(s.dim)[0]]; s.val = {k: [s.y[k]] for k in s.ks}; s.gr = {k: [np.r_[k*s.y[k], G[i]]] for i, k in enumerate(s.ks)}
    def pad(s):
        s.pts = [np.r_[p, np.zeros(s.dim-len(p))] for p in s.pts]
        for k in s.ks: s.gr[k] = [np.r_[g, np.zeros(s.dim-len(g))] for g in s.gr[k]]
    def cov(s, k, P, R):   # (값, 축별 도함수) 의 공분산, 점 목록 P x R
        c = s.c[k]; D = len(P[0]); out = np.zeros((len(P)*(D+1), len(R)*(D+1)))
        for i, x in enumerate(P):
            for j, z in enumerate(R):
                t = x@z; p1 = k*c*t**(k-1); p2 = k*(k-1)*c*t**(k-2) if k > 2 else k*(k-1)*c; b = np.empty((D+1, D+1)); b[0, 0] = c*t**k; b[0, 1:] = p1*x; b[1:, 0] = p1*z; b[1:, 1:] = p1*np.eye(D)+p2*np.outer(z, x)
                out[i*(D+1):(i+1)*(D+1), j*(D+1):(j+1)*(D+1)] = b
        return out
    def prep(s):
        # v 의 바깥 축 하나를 더한 틀에서 관측의 역행렬을 미리 계산 (바깥 축 도함수는 0 으로 관측됨)
        s.pad(); s.P1 = [np.r_[p, 0.] for p in s.pts]; s.inv = {}; s.sol = {}; s.Kr = {}
        for k in s.ks:
            C = s.cov(k, s.P1, s.P1); s.inv[k] = np.linalg.pinv(C, rcond=1e-10, hermitian=True); ob = np.concatenate([np.r_[s.val[k][i], s.gr[k][i], 0.] for i in range(len(s.pts))]); s.sol[k] = s.inv[k]@ob
            T = np.array([[p@r for r in s.pts] for p in s.pts]); s.Kr[k] = np.linalg.pinv(k*s.c[k]*T**(k-1), hermitian=True)
    def cond(s, k, x):     # x 에서 (값, 기울기) 의 조건부 평균과 공분산
        C = s.cov(k, [x], s.P1); return C@s.sol[k], s.cov(k, [x], [x])-C@s.inv[k]@C.T
    def perp(s, k, x):     # 틀 밖 방향 하나의 기울기 조건부 분산
        t = np.array([x@p for p in s.P1]); a = k*s.c[k]*t**(k-1); return k*s.c[k]*(x@x)**(k-1)-a@s.Kr[k]@a
    def rate(s, z):        # z: v 의 틀 사영 (축 0 성분은 q)
        z = np.r_[s.q, z]; r = 1-z@z
        if r <= 1e-9: return -9.
        x = np.r_[z, np.sqrt(r)]; D = len(x); m, C = zip(*(s.cond(k, x) for k in s.ks)); n = len(s.ks)
        J = np.zeros((n+D, n+D)); res = np.zeros(n+D)            # 변수: F_k(v), 전체 기울기
        for i, k in enumerate(s.ks):
            J[i, i] = C[i][0, 0]; J[i, n:] = C[i][0, 1:]; J[n:, i] = C[i][1:, 0]; J[n:, n:] += C[i][1:, 1:]; res[i] = s.y[k]-m[i][0]; res[n:] -= m[i][1:]
        res[n:] += s.mu*x; pv = sum(s.perp(k, x) for k in s.ks)
        return .5*np.log(r)-.5*np.log(pv/s.A)-.5*res@np.linalg.pinv(J, rcond=1e-10, hermitian=True)@res+s.base
    def best(s, z0=None):
        s.prep(); D = s.dim-1; st = [np.zeros(D)] if z0 is None else [np.r_[z0, np.zeros(D-len(z0))]]; o = [minimize(lambda z: -s.rate(z), a, method='BFGS', options=dict(gtol=1e-9)) for a in st+[st[0]+1e-2]]
        i = int(np.argmin([a.fun for a in o])); return -o[i].fun, o[i].x
    def reveal(s, z):      # 새 중심 m = (q, z) 에서 값과 기울기 공개
        x = np.r_[s.q, z, 0.]; new = {k: s.cond(k, x) for k in s.ks}; pv = {k: s.perp(k, x) for k in s.ks}; n = len(s.ks); D = s.dim
        for i, k in enumerate(s.ks):
            m = new[k][0]; g = np.zeros(D+n); g[:D] = m[1:1+D]; g[D+i] = np.sqrt(max(pv[k], 0)); s.val[k].append(m[0]); s.gr[k].append(g)
        s.pts.append(np.r_[s.q, z]); s.dim = D+n; return x@x
if __name__ == '__main__':
    from lower_marks import parts; from typical_neighbours import T, M
    co = {2: .6, 3: .36, 8: .04}; cm = {k: M(str(v)) for k, v in co.items()}; E = 1.571
    for q in (.3, .42, .5, .7):
        L, K = parts(co, q); g = np.linspace(q*q, q+.3*(1-q), 60)[1:]; t = [float(T(cm, M(str(E)), M(q), M(r))) for r in g]; i = int(np.argmin(t)); R = Rev(co, E, q); s = 'q %.2f Delta %.3e | T 최소 %.4e (r=%.3f) |' % (q, L+E*E*K, t[i], g[i]); z = None
        for step in range(4):
            v, z = R.best(z); s += ' %d단계 %.4e (r=%.4f)' % (step+1, v, q*q+z@z)
            if step < 3: R.reveal(z)
        print(s, flush=True)
