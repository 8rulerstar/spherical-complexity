"""두 줄 사슬: 단계 i 에서 F_k(m_i), grad F_k(m_i), Hess F_k(m_i) nu_i 를 공개한다.
새 성분 W_k, H_k (차수마다 2x2 공분산 k c_k dLambda_k). m += sum(a_k W_k + b_k H_k), nu += sum(c_k W_k + d_k H_k).
u 단계: m_1 = q u + sum(a_k p_k1 + b_k p_k2) g_k, nu_1 = tau u + sum(c_k p_k1 + d_k p_k2) g_k, p_k = (q^{k-1}, (k-1) q^{k-2} tau)."""
import numpy as np
from chain import Chain
pw = lambda c, x, n: 0. if c == 0 else c*x**n
def lam(k, r, p, s): return np.array([[r**(k-1), pw(k-1, r, k-2)*p], [pw(k-1, r, k-2)*p, pw((k-1)*(k-2), r, k-3)*p*p+pw(k-1, r, k-2)*s]])
class Chain2(Chain):
    SC = None   # 걸음별 배율(고친 사슬 시험용). SC[it] 는 m_{it+1} -> m_{it+2} 걸음에 곱한다. None 이면 원래 사슬
    def __init__(s, co, E, q, ab, tau, n, dt=0., dk=0.):
        s.c = np.array([float(v) for v in co.values()]); s.k = np.array(list(co)); c, k = s.c, s.k; K = len(k); s.A = A = (k*c).sum(); B = (k*(k-1)*c).sum(); b = E/(c.sum()+A*A/(B-A)); d = b*A/(B-A); s.y = c*(b+k*d); s.mu = (k*s.y).sum(); s.base = (s.y**2/(2*c)).sum(); q = float(q); s.ab = ab = np.asarray(ab, float)   # ab[k] = [[a,b],[c,d]]
        kc = k*c; w, U = np.linalg.eigh(np.diag(kc)-np.outer(kc, kc)/A); G = (U*np.sqrt(np.maximum(w, 0)))[:, w > 1e-12]; g = G.shape[1]; s.D = D = 1+g+2*K*n; gu = np.zeros((K, D)); gu[:, 1:1+g] = G; u = np.eye(D)[0]
        P = np.array([[q**(j-1), pw(j-1, q, j-2)*tau] for j in k]); t = np.einsum('ka,ka,kd->d', ab[:, 0], P, gu); kp = np.einsum('ka,ka,kd->d', ab[:, 1], P, gu); t = t+np.r_[0., np.resize(dt, g), np.zeros(D-1-g)]; kp = kp+np.r_[0., np.resize(dk, g), np.zeros(D-1-g)]; m = q*u+t; nu = tau*u+kp; tg, kg = gu@t, gu@kp
        s.f = f = q**k*s.y+q**(k-1.)*tg; gr = np.array([(j*q**(j-1)*s.y[i]+pw(j-1, q, j-2)*tg[i])*u+q**(j-1)*gu[i] for i, j in enumerate(k)])
        hs = np.array([(tau*(pw(j*(j-1), q, j-2)*s.y[i]+pw((j-1)*(j-2), q, j-3)*tg[i])+pw(j-1, q, j-2)*kg[i])*u+pw(j-1, q, j-2)*tau*gu[i] for i, j in enumerate(k)])
        Np = [pw((j-1)**2, q, 2*j-4)*np.outer(u, u) for j in k]; Lo = [np.outer(p, p) for p in P]; Do = [np.outer(P[i], pw(j-1, q, j-2)*u) for i, j in enumerate(k)]; Eo = [np.outer(P[i], pw((j-1)*(j-2), q, j-3)*tau*u) for i, j in enumerate(k)]; s.hist = []; s.ok = True; s.Os = []
        for it in range(n):
            r, p, sg = m@m, m@nu, nu@nu; s.hist.append((r, p, sg)); O = np.zeros((K, 2, D)); de = np.zeros(D); et = np.zeros(D); st = []
            if r > .995: s.ok = False; return
            for i, j in enumerate(k):
                L = lam(j, r, p, sg); dL = L-Lo[i]; e, V = np.linalg.eigh(dL); e = np.maximum(e, 0); O[i][:, 1+g+2*K*it+2*i:1+g+2*K*it+2*i+2] = np.sqrt(kc[i])*V*np.sqrt(e); iv = (V*np.where(e > 1e-13*max(e.max(), 1e-300), 1/np.maximum(e, 1e-300), 0))@V.T
                Dn = np.array([pw(j-1, r, j-2)*m, pw((j-1)*(j-2), r, j-3)*p*m+pw(j-1, r, j-2)*nu]); En = (j-1)*(j-2)*np.array([pw(1, r, j-3)*p*m, (pw(j-3, r, j-4)*p*p+r**(j-3.)*sg)*m+r**(j-3.)*p*nu]) if j > 2 else np.zeros((2, D))
                dD, dE = Dn-Do[i], En-Eo[i]; Np[i] = Np[i]+dD.T@iv@dD; Lo[i], Do[i], Eo[i] = L, Dn, En; st.append((iv, dD, dE)); de += ab[i, 0]@O[i]; et += ab[i, 1]@O[i]
            if Chain2.SC is not None and it < len(Chain2.SC): de = de*Chain2.SC[it]
            gr = gr+O[:, 0]; hs = hs+O[:, 1]; s.m, s.nu, s.r, s.f, s.gr, s.hs = m, nu, r, f, gr, hs; s.O = O
            if it < n-1:
                f = f+O[:, 0]@de; gn, hn = gr.copy(), hs.copy()
                for i in range(K):
                    iv, dD, dE = st[i]; od, oe = iv@(O[i]@de), iv@(O[i]@et); gn[i] += od@dD; hn[i] += od@dE+oe@dD
                gr, hs = gn, hn; m = m+de; nu = nu+et
        s.N = [Np[i]/(j-1)**2 for i, j in enumerate(k)]; s.low = s.expo(None)
def brute(co, E, q, ab, tau, n, ts):
    """공개 자료 전체의 공분산으로 직접 계산. 사슬의 m_i, nu_i 와 공개값은 틀 좌표에서 새로 만든다."""
    C1 = [Chain2(co, E, q, ab, tau, i) for i in range(1, n+1)]; C = C1[-1]; D = C.D; Dt = D+2; pad = lambda v: np.r_[v, np.zeros(Dt-len(v))]; ks = C.k
    def cov(k, X, Y):    # X: (x, a1, a2) 목록. D_a1 D_a2 F(x) (None 이면 생략)
        out = np.zeros((len(X), len(Y)))
        for i, (x, a1, a2) in enumerate(X):
            for j, (y, b1, b2) in enumerate(Y):
                P = np.array([[0. if (p is None or z is None) else p@z for z in (y, b1, b2)] for p in (x, a1, a2)]); A_ = [z for z, v in ((1, a1), (2, a2)) if v is not None]; B_ = [z for z, v in ((1, b1), (2, b2)) if v is not None]; tot = 0.
                import itertools                 # a 들과 b 들의 부분 짝짓기
                for h in range(min(len(A_), len(B_))+1):
                    for sa in itertools.combinations(A_, h):
                        for sb in itertools.permutations(B_, h):
                            ra = [z for z in A_ if z not in sa]; rb = [z for z in B_ if z not in sb]; cnt = h+len(ra)+len(rb); co_ = np.prod([k-z for z in range(cnt)])
                            if co_ == 0: continue
                            tot += co_*P[0, 0]**(k-cnt)*np.prod([P[z, w] for z, w in zip(sa, sb)])*np.prod([P[z, 0] for z in ra])*np.prod([P[0, z] for z in rb])
                out[i, j] = tot
        return out
    I = np.eye(Dt); u = I[0]; res = {}
    def val(V):
        K, p = len(ks), len(V); Z = K+Dt; J = np.zeros((p*Z, p*Z)); R = np.zeros(p*Z); 
        for i, k in enumerate(ks):
            ob = [(u, None, None)]+[(u, e, None) for e in I]; y = [C.y[i]]+[k*C.y[i] if e == 0 else 0. for e in range(Dt)]
            G = np.zeros(Dt); w, U = np.linalg.eigh(np.diag(ks*C.c)-np.outer(ks*C.c, ks*C.c)/C.A); Gm = (U*np.sqrt(np.maximum(w, 0)))[:, w > 1e-12]; y = np.array(y); y[2:2+Gm.shape[1]] = Gm[i]
            for c in C1:
                m, nu = pad(c.m), pad(c.nu); ob += [(m, None, None)]+[(m, e, None) for e in I]+[(m, nu, e) for e in I]; y = np.r_[y, c.f[i], pad(c.gr[i]), pad(c.hs[i])]
            X = [z for v in V for z in [(v, None, None)]+[(v, e, None) for e in I]]; Coo = cov(k, ob, ob); Cxo = cov(k, X, ob); iv = np.linalg.pinv(Coo, rcond=1e-11, hermitian=True); res['cons'] = max(res.get('cons', 0), np.abs(Coo@iv@y-y).max()); mean = Cxo@iv@y; S = C.c[i]*(cov(k, X, X)-Cxo@iv@Cxo.T); T = np.zeros((p*Z, len(X)))
            for a in range(p): T[a*Z+i, a*(Dt+1)] = 1; T[a*Z+K:(a+1)*Z, a*(Dt+1)+1:(a+1)*(Dt+1)] = np.eye(Dt); R[a*Z+i] += C.y[i]
            J += T@S@T.T; R -= T@mean
        for a in range(p): R[a*Z+K:(a+1)*Z] += C.mu*V[a]
        return -.5*R@np.linalg.pinv(J, rcond=1e-11, hermitian=True)@R
    r = C.r; w = np.sqrt(1-r); x1 = lambda s: (ks*C.c*(s**(ks-1.)-r**(ks-1.))).sum(); m = pad(C.m); v1 = m+w*I[-1]; low = .5*np.log(1-r)-.5*np.log(x1(1.)/C.A)+val([v1])+C.base; Q = []
    for t in ts:
        v2 = m+w*(t*I[-1]+np.sqrt(1-t*t)*I[-2]); a, b = x1(1.), x1(r+(1-r)*t); Q.append(np.log(1-r)+.5*np.log(1-t*t)-.5*np.log((a*a-b*b)/C.A**2)+val([v1, v2])+2*C.base-2*low+.0)
    return C, low, Q, res['cons']
if __name__ == '__main__':
    rng = np.random.default_rng(3)
    for co, E, q in (({2: .3, 3: .56, 20: .14}, 1.65, .5), ({2: .6, 3: .36, 8: .04}, 1.576, .55), ({3: .5, 4: .5}, 1.6, .5)):
        K = len(co); ab = np.array([[[.6+.05*rng.normal(), .1*rng.normal()], [.2*rng.normal(), .15*rng.normal()]] for _ in range(K)])
        for n in (1, 2, 3):
            C, low, Q, cons = brute(co, E, q, ab, .13, n, (.3, -.4)); print(list(co), 'n=%d low 직접 %.9f 사슬 %.9f | Q(.3) %.8f %.8f | Q(-.4) %.8f %.8f | 자료 정합 %.0e' % (n, low, C.low, Q[0], C.Q(.3), Q[1], C.Q(-.4), cons), 'r,rho,sig', np.round(C.hist[-1], 4), flush=True)
