"""이웃 수의 하한. 중심 m_1..m_i 를 공개한 뒤, 공개된 공간으로의 사영이 정확히 m_i 인 v 만 센다. r = |m_i|^2.
low = 조건부 1차 모멘트 지수 - Sigma.  Q(t) = 두 이웃 v, v' (v.v' = r + (1-r) t) 의 조건부 쌍 지수 - 2(Sigma+low).  Q(0) = 0 이어야 한다."""
from reveal import *
from multiprocessing import Pool
class Low(Rev):
    def setup(s, m):       # 마지막 중심 m (틀 좌표, 축 0 포함), 바깥 축 두 개
        s.pad(); s.m = np.r_[m, np.zeros(s.dim-len(m))]; s.r = s.m@s.m; s.P2 = [np.r_[p, 0., 0.] for p in s.pts]; s.i2 = {}; s.s2 = {}
        T = np.array([[p@w for w in s.pts] for p in s.pts]); s.K2 = {}
        for k in s.ks:
            C = s.cov(k, s.P2, s.P2); s.i2[k] = np.linalg.pinv(C, rcond=1e-11, hermitian=True); s.s2[k] = s.i2[k]@np.concatenate([np.r_[s.val[k][i], s.gr[k][i], 0., 0.] for i in range(len(s.pts))]); s.K2[k] = np.linalg.pinv(k*s.c[k]*T**(k-1), hermitian=True)
        s.low = s.expo([np.r_[s.m, np.sqrt(1-s.r), 0.]])
    def expo(s, V):
        n = len(s.ks); D = len(V[0]); g = len(V); J = np.zeros((g*(n+D),)*2); res = np.zeros(g*(n+D)); PP = np.zeros((g, g))
        for i, k in enumerate(s.ks):
            C0 = s.cov(k, V, s.P2); C = s.cov(k, V, V)-C0@s.i2[k]@C0.T; mean = C0@s.s2[k]; S = np.zeros((g*(n+D), g*(D+1)))
            for a in range(g): S[a*(n+D)+i, a*(D+1)] = 1; S[a*(n+D)+n:(a+1)*(n+D), a*(D+1)+1:(a+1)*(D+1)] = np.eye(D); res[a*(n+D)+i] += s.y[k]
            J += S@C@S.T; res -= S@mean; t = np.array([[x@p for p in s.P2] for x in V]); a_ = k*s.c[k]*t**(k-1); PP += k*s.c[k]*np.array([[x@w for w in V] for x in V])**(k-1)-a_@s.K2[k]@a_.T
        for a in range(g): res[a*(n+D)+n:(a+1)*(n+D)] += s.mu*V[a]
        vol = .5*np.log(1-s.r) if g == 1 else np.log(1-s.r)+.5*np.log(1-s.t*s.t)
        return vol-.5*np.log(np.linalg.det(PP/s.A))-.5*res@np.linalg.pinv(J, rcond=1e-11, hermitian=True)@res+g*s.base
    def Q(s, t):
        s.t = t; w = np.sqrt(1-s.r); return s.expo([np.r_[s.m, w, 0.], np.r_[s.m, w*t, w*np.sqrt(1-t*t)]])-2*s.low
def run(co, E, q, steps, tm=30):
    import time; t0 = time.time(); R = Low(co, E, q); z = None; out = []
    for i in range(steps):
        v, z = R.best(z); R.reveal(z); R.setup(np.r_[q, z]); out.append((v, R.low, R.r)); 
        if time.time()-t0 > tm: break
    return R, out
TS = np.r_[-.999, np.arange(-.98, -.01, .02), -.005, -.001, .001, .005, np.arange(.02, .99, .02), .99, .999, .9999]
def job(a):
    R, o = run(*a); Q = [R.Q(t) for t in TS]; i = int(np.argmax(Q)); return a, o, R.Q(0.), Q[i], TS[i], (R.Q(.001)+R.Q(-.001))/2e-6
if __name__ == '__main__':
    A = {2: .6, 3: .36, 8: .04}; C = {2: .3, 3: .56, 20: .14}
    with Pool(8) as P:
        for a, o, q0, qm, tm, c in P.imap(job, [(A, 1.571, .5, 6), (A, 1.576, .45, 8), (A, 1.576, .55, 8), (A, 1.574, .5, 9), (C, 1.66, .5, 6), (C, 1.65, .5, 9), (C, 1.64, .5, 6)], 1):
            print(a[1:], '| 위 상한', ' '.join('%.1e' % x[0] for x in o), '| 하한', ' '.join('%.1e' % x[1] for x in o), '| r %.3f' % o[-1][2], '| Q(0) %.1e 최대 Q %.2e (t=%.3f) Q/t^2 근처 %.3f' % (q0, qm, tm, c), flush=True)
