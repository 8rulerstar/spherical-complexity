"""상수 계수 a_k 로 고른 중심의 사슬: m_1 = q u + sum a0_k g_k(u) (기본 a0_k = a_k q^{k-1}), m_{i+1} = m_i + sum a_k W_k^i (W_k^i = grad F_k(m_i) 의 새 성분).
가리기(screening) 로 모든 조건부 평균과 공분산이 닫힌 식이 된다. low = 이웃 수의 하한 지수, Q(t) = 쌍 지수 (Q(0)=0)."""
import numpy as np
class Chain:
    def __init__(s, co, E, q, a, n, a0=None):
        s.c = np.array([float(v) for v in co.values()]); s.k = np.array(list(co)); c, k = s.c, s.k; K = len(k); s.a = a = np.asarray(a, float)
        s.A = A = (k*c).sum(); B = (k*(k-1)*c).sum(); b = E/(c.sum()+A*A/(B-A)); d = b*A/(B-A); s.y = c*(b+k*d); s.mu = (k*s.y).sum(); s.base = (s.y**2/(2*c)).sum()
        kc = k*c; w, U = np.linalg.eigh(np.diag(kc)-np.outer(kc, kc)/A); G = (U*np.sqrt(np.maximum(w, 0)))[:, w > 1e-12]; g = G.shape[1]; D = 1+g+K*n; s.D = D
        gu = np.zeros((K, D)); gu[:, 1:1+g] = G; u = np.eye(D)[0]; qq = float(q); a0 = a*qq**(k-1.) if a0 is None else np.asarray(a0, float); tau = G@(G.T@a0); m = q*u+a0@gu; r = m@m
        f = qq**k*s.y+qq**(k-1)*tau; gr = np.outer(k*qq**(k-1)*s.y+(k-1)*qq**(k-2.)*tau, u)+(qq**(k-1.))[:, None]*gu
        s.N = [np.outer(qq**(kk-2.)*u, qq**(kk-2.)*u) for kk in k]; pm = u; pr = None; s.rs = [r]; s.ok = True
        for i in range(n):
            v = kc*(r**(k-1.)-(qq**(2*k-2.) if pr is None else pr**(k-1.))); W = np.zeros((K, D)); W[np.arange(K), 1+g+K*i+np.arange(K)] = np.sqrt(np.maximum(v, 0)); gr = gr+W
            Dl = [r**(kk-2.)*m-(qq**(2*kk-3.)*u if pr is None else pr**(kk-2.)*pm) for kk in k]
            for j in range(K): s.N[j] = s.N[j]+np.outer(Dl[j], Dl[j])*kc[j]/v[j]
            s.m, s.r, s.f, s.gr = m, r, f, gr
            if i < n-1:
                de = a@W; rn = r+de@de
                if rn > .99: s.ok = False; return
                f = f+a*v; gr = gr+(kc*(k-1)*a)[:, None]*np.array(Dl); pm, pr = m, r; m = m+de; r = rn; s.rs.append(r)
        s.low = s.expo(None)
    def expo(s, t):
        k, c, K, D, r, m = s.k, s.c, len(s.k), s.D, s.r, s.m; w = np.sqrt(1-r); V = [np.array([w, 0.])]+([] if t is None else [np.array([w*t, w*np.sqrt(1-t*t)])]); p = len(V); q_ = 2 if p == 2 else 1; V = [x[:q_] for x in V]; Z = K+D+q_
        J = np.zeros((p*Z, p*Z)); PP = np.zeros((p, p)); I = np.eye(D); mm = np.outer(m, m)
        for a in range(p):
            for b in range(p):
                x, z = V[a], V[b]; om = x@z; S = r+om; X = np.zeros((Z, Z)); h1 = k*c*(S**(k-1.)-r**(k-1.)); h2 = k*(k-1)*c*(S**(k-2.)-r**(k-2.)); full = k*(k-1)*c*S**(k-2.)
                X[range(K), range(K)] = c*(S**k-r**k-k*om*r**(k-1.)); e = np.outer(h1-om*k*(k-1)*c*r**(k-2.), m); X[:K, K:K+D] = e; X[K:K+D, :K] = e.T
                X[K:K+D, K:K+D] = h1.sum()*I+h2.sum()*mm-sum(om*k[j]*(k[j]-1)**2*c[j]*s.N[j] for j in range(K))
                X[:K, K+D:] = np.outer(h1, x); X[K+D:, :K] = np.outer(z, h1); X[K:K+D, K+D:] = h2.sum()*np.outer(m, x); X[K+D:, K:K+D] = h2.sum()*np.outer(z, m)
                X[K+D:, K+D:] = h1.sum()*np.eye(q_)+full.sum()*np.outer(z, x); J[a*Z:(a+1)*Z, b*Z:(b+1)*Z] = X; PP[a, b] = h1.sum()
        R = np.concatenate([np.r_[s.y-s.f, s.mu*m-s.gr.sum(0), s.mu*x] for x in V]); vol = .5*np.log(1-r) if p == 1 else np.log(1-r)+.5*np.log(1-t*t)
        if 2 in k: # 이차항은 fiber 위에서 값과 기울기가 종속일 수 있어 pinv
            q2 = R@np.linalg.pinv(J, rcond=1e-12, hermitian=True)@R
        else: q2 = R@np.linalg.solve(J, R)
        return vol-.5*np.log(np.linalg.det(PP/s.A))-.5*q2+p*s.base
    def Q(s, t): return s.expo(t)-2*s.low
if __name__ == '__main__':
    from lower_nb import Low
    for co, E, q, a in (({2: .6, 3: .36, 8: .04}, 1.576, .45, [.68, .67, .59]), ({2: .3, 3: .56, 20: .14}, 1.66, .5, [.66, .62, .02]), ({3: .5, 4: .5}, 1.65, .4, [.4, .5])):
        R = Low(co, E, q); z = (np.asarray(a)*q**(np.array(R.ks)-1.))@np.array([R.gr[k][0][1:] for k in R.ks])
        for n in (1, 2, 3):
            R.prep(); R.reveal(z); R.setup(np.r_[q, z]); C = Chain(co, E, q, a, n); print(n, 'low %.10f %.10f | Q(.3) %.9f %.9f | Q(-.5) %.9f %.9f | Q(0) %.1e | r %.6f %.6f' % (R.low, C.low, R.Q(.3), C.Q(.3), R.Q(-.5), C.Q(-.5), C.Q(0.), R.r, C.r))
            K = len(R.ks); z = np.r_[z, [a[j]*R.gr[k][-1][R.dim-K+j] for j, k in enumerate(R.ks)]]
