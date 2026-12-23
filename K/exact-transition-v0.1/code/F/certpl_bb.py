# modelB/mk.py 가 ../certpl_bb.py 에서 만든 사본. 직접 고치지 말 것
"""심은 고정점의 구간 인증, 2부: sup_z R_pl(q0;q',z) < 0 을 q' 구간 전체에서. 입력은 certpl_const.py 의 npz.
상계: 임의의 (a, s) (승수) 와 임의의 백색 좌표 w 에 대해  L = sum a_k F_k(v) + d_s F(v), h = sum w_j D_j (D_j: 백색화한 심은 자료) 라 하면
  res^T J^+ res >= 2 (목표.a - E[L|D]) - Var_u(L | D),  Var(L|D) <= Var(L - h) = Var(L) - 2 Cov(L,h) + |w|^2   (D 의 선형결합 h 는 무엇이든 된다)
이므로 R_pl <= .5 log(1-|z|^2) - .5 log(V/A) + base - [ sum a_k y_k + mu s.v - L(M) - .5 Var L + L(H) - .5|w|^2 ],
 M = 평균장, H = h 의 공분산 함수, 둘 다 (u.x)^{k-1}(al.x)+(m.x)^{k-1}(be.x)+(m.x)^{k-2}(nu.x)(ga.x) 꼴. Var L = sum c_k(a_k^2+2 a_k k(s.v)+k(k-1)(s.v)^2+k|s|^2).
상자: U(B) <= U(중심) + sum |g_i(중심)| h_i + (2차항, 상자 위의 구간 헤시안). 전방 미분을 구간으로. (a,s,w) 는 상자 중심의 부동소수 최적값(엄밀성에 무관).
구간 산술: float64 사칙과 sqrt 의 결과를 2.3e-16 배 + 1e-300 만큼 바깥으로(한 ulp 이상). log 는 libm 값을 상대 1e-14 + 절대 1e-300 만큼 넓힘(가정: libm 의 log 오차가 이보다 작다. 증명문에 명시할 것).
사용: certpl_bb.py 상수.npz q1분자 q2분자 분모 [프로세스 수] [띠 수]"""
import sys, time, numpy as np, math
from numba import njit
from mdl import K3
KS = np.array([2, 3, K3]); INF = np.inf
@njit(inline="always", cache=True)
def dn(x): return x-(abs(x)*2.3e-16+1e-300)   # 1 ulp 이상 아래: 정확 반올림된 연산의 참값은 이보다 크거나 같다
@njit(inline="always", cache=True)
def up(x): return x+(abs(x)*2.3e-16+1e-300)
@njit(inline="always", cache=True)
def imul(a, b, c, d):
    p, q, r, s = a*c, a*d, b*c, b*d; return dn(min(p, q, r, s)), up(max(p, q, r, s))
# 제트: 배열 (n,2), 변수 (z0,z1,z2,e). n = 5: 값과 1차. n = 15: 그 뒤에 2차 미분 (HI,HJ 순서). E 에 의존하는 상수는 (3,2) 배열 (값, d/de, d2/de2)
HI = np.array([1, 1, 1, 1, 2, 2, 2, 3, 3, 4]); HJ = np.array([1, 2, 3, 4, 2, 3, 4, 3, 4, 4])
@njit(cache=True)
def jmul(x, y):
    n = x.shape[0]; o = np.empty((n, 2)); o[0, 0], o[0, 1] = imul(x[0, 0], x[0, 1], y[0, 0], y[0, 1])
    for i in range(1, n):
        a, b = imul(x[i, 0], x[i, 1], y[0, 0], y[0, 1]); c, d = imul(x[0, 0], x[0, 1], y[i, 0], y[i, 1]); lo = dn(a+c); hi = up(b+d)
        if i > 4:
            k, l = HI[i-5], HJ[i-5]; a, b = imul(x[k, 0], x[k, 1], y[l, 0], y[l, 1]); c, d = imul(x[l, 0], x[l, 1], y[k, 0], y[k, 1]); lo = dn(lo+dn(a+c)); hi = up(hi+up(b+d))
        o[i, 0] = lo; o[i, 1] = hi
    return o
@njit(cache=True)
def jadd(x, y):
    n = x.shape[0]; o = np.empty((n, 2))
    for i in range(n): o[i, 0] = dn(x[i, 0]+y[i, 0]); o[i, 1] = up(x[i, 1]+y[i, 1])
    return o
@njit(cache=True)
def jsc(x, a, b):   # 구간 상수배
    n = x.shape[0]; o = np.empty((n, 2))
    for i in range(n): o[i, 0], o[i, 1] = imul(x[i, 0], x[i, 1], a, b)
    return o
@njit(cache=True)
def jcst(a, b, n):
    o = np.zeros((n, 2)); o[0, 0] = a; o[0, 1] = b; return o
@njit(cache=True)
def jE(x, c):   # c: (3,2) E-제트
    o = jsc(x, c[0, 0], c[0, 1]); n = x.shape[0]; a, b = imul(x[0, 0], x[0, 1], c[1, 0], c[1, 1]); o[4, 0] = dn(o[4, 0]+a); o[4, 1] = up(o[4, 1]+b)
    if n > 5:
        for i in range(5, n):
            k, l = HI[i-5], HJ[i-5]
            if l == 4:
                a, b = imul(x[k, 0], x[k, 1], c[1, 0], c[1, 1])
                if k == 4: a *= 2; b *= 2; p, q = imul(x[0, 0], x[0, 1], c[2, 0], c[2, 1]); a = dn(a+p); b = up(b+q)
                o[i, 0] = dn(o[i, 0]+a); o[i, 1] = up(o[i, 1]+b)
    return o
@njit(cache=True)
def jEc(c, n): return jE(jcst(1., 1., n), c)
@njit(cache=True)
def emul(x, y):   # E-제트의 곱
    o = np.empty((3, 2)); o[0, 0], o[0, 1] = imul(x[0, 0], x[0, 1], y[0, 0], y[0, 1]); a, b = imul(x[1, 0], x[1, 1], y[0, 0], y[0, 1]); c, d = imul(x[0, 0], x[0, 1], y[1, 0], y[1, 1]); o[1, 0] = dn(a+c); o[1, 1] = up(b+d)
    a, b = imul(x[2, 0], x[2, 1], y[0, 0], y[0, 1]); c, d = imul(x[0, 0], x[0, 1], y[2, 0], y[2, 1]); p, q = imul(x[1, 0], x[1, 1], y[1, 0], y[1, 1]); o[2, 0] = dn(dn(a+c)+2*p); o[2, 1] = up(up(b+d)+2*q); return o
@njit(cache=True)
def esc(x, a, b):
    o = np.empty((3, 2))
    for i in range(3): o[i, 0], o[i, 1] = imul(x[i, 0], x[i, 1], a, b)
    return o
@njit(cache=True)
def eadd(x, y):
    o = np.empty((3, 2))
    for i in range(3): o[i, 0] = dn(x[i, 0]+y[i, 0]); o[i, 1] = up(x[i, 1]+y[i, 1])
    return o
@njit(cache=True)
def jdot(c, v):   # c: (4,3,2) E-제트 벡터, v: (4,n,2) 제트 벡터
    o = jE(v[0], c[0])
    for i in range(1, 4): o = jadd(o, jE(v[i], c[i]))
    return o
@njit(cache=True)
def jpow(x, n):
    if n == 0: return jcst(1., 1., x.shape[0])
    o = x
    for i in range(n-1): o = jmul(o, x)
    return o
@njit(cache=True)
def jfn(x, f0, f1, a, b, c, d):   # f(x): 값 [f0,f1], f' [a,b], f'' [c,d]
    n = x.shape[0]; o = np.empty((n, 2)); o[0, 0] = f0; o[0, 1] = f1
    for i in range(1, n):
        lo, hi = imul(x[i, 0], x[i, 1], a, b)
        if i > 4:
            k, l = HI[i-5], HJ[i-5]; p, q = imul(x[k, 0], x[k, 1], x[l, 0], x[l, 1])
            if k == l: p = max(p, 0.)
            p, q = imul(p, q, c, d); lo = dn(lo+p); hi = up(hi+q)
        o[i, 0] = lo; o[i, 1] = hi
    return o
@njit(cache=True)
def jlog(x):   # x > 0
    a, b = math.log(x[0, 0]), math.log(x[0, 1]); r0, r1 = dn(1/x[0, 1]), up(1/x[0, 0]); return jfn(x, a-1e-14*abs(a)-1e-15, b+1e-14*abs(b)+1e-15, r0, r1, -up(r1*r1), -dn(r0*r0))
@njit(cache=True)
def point(z, h, n):   # 제트 벡터 v = (z0,z1,z2,w), 1-|z|^2
    v = np.zeros((4, n, 2)); r = jcst(1., 1., n)
    for i in range(3):
        v[i, 0, 0] = dn(z[i]-h[i]); v[i, 0, 1] = up(z[i]+h[i]); v[i, 1+i, 0] = 1.; v[i, 1+i, 1] = 1.
        sq = jmul(v[i], v[i])
        if v[i, 0, 0] < 0 < v[i, 0, 1]: sq[0, 0] = 0.
        r = jadd(r, jsc(sq, -1., -1.))
    return v, r
@njit(cache=True)
def setw(v, r):   # w = sqrt(r), w' = 1/(2w), w'' = -1/(4 w^3)
    a, b = dn(math.sqrt(r[0, 0])), up(math.sqrt(r[0, 1])); c, d = dn(.5/b), up(.5/a); v[3] = jfn(r, a, b, c, d, -up(up(up(2*d)*d)*d), -dn(dn(dn(2*c)*c)*c))
@njit(cache=True)
def Vjet(v, T, m, nu, c, A):   # V(z) = A - sum_j <e 방향 백색 자료, d_e F(v)>^2
    n = v.shape[1]; U, Mx, N = v[0], jdot(m, v), jdot(nu, v); o = jcst(A[0], A[1], n)
    for j in range(T.shape[0]-3, T.shape[0]):
        s = jcst(0., 0., n)
        for a in range(3): k = KS[a]; s = jadd(s, jE(jpow(U, k-1), T[j, a, 0, 3])); s = jadd(s, jE(jpow(Mx, k-1), T[j, a, 1, 3])); s = jadd(s, jE(jmul(jpow(Mx, k-2), N), T[j, a, 2, 3]))
        o = jadd(o, jsc(jmul(s, s), -1., -1.))
    return o
@njit(cache=True)
def coef(w, T, M):
    """H - M 의 계수 (E-제트). 합은 부동소수로 하고 반올림 오차의 선험 상계(항 26개 이하: 64 * 1.2e-16 * 절댓값 합)와 T 의 폭을 더해 넓힌다."""
    P = np.empty((3, 3, 4, 3, 2)); n = T.shape[0]; st = (0, n-19, n-11, n-3)
    for a in range(3):
        for t in range(3):
            for i in range(4):
                b0, b1 = (n-3, n) if i == 3 else (st[a], st[a+1])
                for g in range(3):
                    x = -.5*(M[a, t, i, g, 0]+M[a, t, i, g, 1]); ab = abs(x); rd = M[a, t, i, g, 1]-M[a, t, i, g, 0]
                    for j in range(b0, b1): q = .5*(T[j, a, t, i, g, 0]+T[j, a, t, i, g, 1]); x += q*w[j]; ab += abs(q*w[j]); rd += (T[j, a, t, i, g, 1]-T[j, a, t, i, g, 0])*abs(w[j])
                    if ab == 0 and rd == 0: P[a, t, i, g, 0] = 0.; P[a, t, i, g, 1] = 0.; continue
                    rd = rd*1.001+ab*64*1.2e-16+1e-300; P[a, t, i, g, 0] = dn(x-rd); P[a, t, i, g, 1] = up(x+rd)
    return P
@njit(cache=True)
def Vbox(z, h, hd, B, C):
    """상자 위의 V 제트. 값과 기울기를 자연 확장과 중심 전개의 교집합으로 조인다(V 는 E 에 대해 상쇄가 커서 필요)."""
    X = Vjet(point(z, h, 15)[0], B[0], B[2], B[3], B[4], B[7]); Y = Vjet(point(z, h*0., 15)[0], C[0], C[2], C[3], C[4], C[7]); H = np.zeros((4, 4))
    for q in range(10): i, l = HI[q]-1, HJ[q]-1; H[i, l] = H[l, i] = max(abs(X[5+q, 0]), abs(X[5+q, 1]))
    e = 0.
    for i in range(4):
        g = 0.
        for l in range(4): g = up(g+up(H[i, l]*hd[l]))
        e = up(e+up(up(max(abs(Y[1+i, 0]), abs(Y[1+i, 1]))+.5*g)*hd[i])); X[1+i, 0] = max(X[1+i, 0], dn(Y[1+i, 0]-g)); X[1+i, 1] = min(X[1+i, 1], up(Y[1+i, 1]+g))
    X[0, 0] = max(X[0, 0], dn(Y[0, 0]-e)); X[0, 1] = min(X[0, 1], up(Y[0, 1]+e)); return X, Y[:5].copy()
@njit(cache=True)
def Ujet(z, h, al, w, T, M, m, nu, c, y, mu, A, base, logA, n=5):
    st, r, o = Ujet2(z, h, al, w, n, coef(w, T, M), Vjet(point(z, h, n)[0], T, m, nu, c, A), T, M, m, nu, c, y, mu, A, base, logA); return st, (jadd(o, jsc(jlog(r), .5, .5)) if st == 0 and r[0, 0] > 0 else o)
@njit(cache=True)
def Ujet2(z, h, al, w, n, P, V, T, M, m, nu, c, y, mu, A, base, logA):
    """al = (a_2,a_3,a_8,s_0..s_3). 돌려줌: (상태, 1-|z|^2 의 제트, 상계에서 .5 log(1-|z|^2) 를 뺀 것의 제트). 상태 0 정상, 1 원판 밖, 2 상계 없음.
    al[6] = 0 이고 w 의 e 성분(마지막 셋)이 0 이면 상계는 바깥 성분 sqrt(1-|z|^2) 에 의존하지 않으므로 경계를 걸친 상자에도 쓸 수 있다."""
    v, r = point(z, h, n); no = jcst(-INF, INF, n); noe = al[6] == 0 and w[-1] == 0 and w[-2] == 0 and w[-3] == 0
    if r[0, 1] <= 0: return 1, r, no
    if r[0, 0] > 1e-12: setw(v, r)
    elif not noe: return 2, r, no
    if noe: v[3] = 0.
    if V[0, 0] <= 0: return 2, r, no
    o = jsc(jlog(V), -.5, -.5); o = jadd(o, jadd(jcst(dn(logA[0]/2), up(logA[1]/2), n), jEc(base, n)))
    s = np.zeros((4, 3, 2)); s[:, 0, 0] = al[3:]; s[:, 0, 1] = al[3:]; sv = jdot(s, v); U, Mx, N = v[0], jdot(m, v), jdot(nu, v)
    def cd(x):   # E-제트 벡터 x 와 상수 s 의 내적
        q = np.zeros((3, 2))
        for i in range(4): q = eadd(q, esc(x[i], al[3+i], al[3+i]))
        return q
    sm, sn = cd(m), cd(nu); s2 = cd(s)[0]; s0 = al[3]; D = jE(sv, mu); ww0 = ww1 = 0.
    for j in range(len(w)): p, q = imul(w[j], w[j], w[j], w[j]); ww0 = dn(ww0+p); ww1 = up(ww1+q)
    D = jadd(D, jcst(-ww1/2, -ww0/2, n)); sv2 = jmul(sv, sv)
    if sv[0, 0] < 0 < sv[0, 1]: sv2[0, 0] = 0.
    for a in range(3):
        k = KS[a]; aa = al[a]; kf = float(k); D = jadd(D, jEc(esc(y[a], aa, aa), n))
        p, q = imul(aa, aa, aa, aa); p2, q2 = imul(kf, kf, s2[0], s2[1]); vr = jcst(dn(p+p2), up(q+q2), n); p, q = imul(2*kf, 2*kf, aa, aa); vr = jadd(vr, jsc(sv, p, q)); vr = jadd(vr, jsc(sv2, kf*(kf-1), kf*(kf-1))); p, q = imul(c[a, 0], c[a, 1], -.5, -.5); D = jadd(D, jsc(vr, p, q))
        Up2, Mp2 = jpow(U, k-2), jpow(Mx, k-2); Up1, Mp1 = jmul(Up2, U), jmul(Mp2, Mx); X0, X1, X2 = jdot(P[a, 0], v), jdot(P[a, 1], v), jdot(P[a, 2], v); d0, d1, d2 = cd(P[a, 0]), cd(P[a, 1]), cd(P[a, 2])
        t = jadd(jadd(jmul(Up1, X0), jmul(Mp1, X1)), jmul(jmul(Mp2, N), X2)); D = jadd(D, jsc(t, aa, aa))
        p, q = imul(kf-1, kf-1, s0, s0); D = jadd(D, jsc(jmul(Up2, X0), p, q)); D = jadd(D, jE(Up1, d0))
        D = jadd(D, jE(jmul(Mp2, X1), esc(sm, kf-1, kf-1))); D = jadd(D, jE(Mp1, d1))
        if k > 2: D = jadd(D, jE(jmul(jmul(jpow(Mx, k-3), N), X2), esc(sm, kf-2, kf-2)))
        D = jadd(D, jE(jmul(Mp2, X2), sn)); D = jadd(D, jE(jmul(Mp2, N), d2))
    return 0, r, jadd(o, jsc(D, -1., -1.))
@njit(cache=True)
def duals(z, Tm, Mm, mm, num, cm, ym, mum, lam=0., noe=False):
    """상자 중심의 부동소수 최적 승수 (엄밀성과 무관). J = Cov(Z) - B B^T, a = J^+ res, w = B^T a."""
    nT = Tm.shape[0]; r = max(1-(z**2).sum(), 1e-9); v = np.array([z[0], z[1], z[2], math.sqrt(r)]); U, Mx, N = v[0], mm@v, num@v; e0 = np.array([1., 0, 0, 0]); J = np.zeros((7, 7)); B = np.zeros((7, nT)); mean = np.zeros(7)
    for j in range(nT+1):
        for a in range(3):
            k = KS[a]; C = Mm[a] if j == nT else Tm[j, a]; X0, X1, X2 = C[0]@v, C[1]@v, C[2]@v; U2, M2 = U**(k-2), Mx**(k-2); f = U2*U*X0+M2*Mx*X1+M2*N*X2
            g = (k-1)*U2*X0*e0+U2*U*C[0]+((k-1)*M2*X1+(k-2)*(Mx**(k-3) if k > 2 else 0.)*N*X2)*mm+M2*Mx*C[1]+M2*X2*num+M2*N*C[2]
            if j == nT: mean[a] += f; mean[3:] += g
            else: B[a, j] += f; B[3:, j] += g
    for a in range(3):
        k = KS[a]; J[a, a] = cm[a]
        for i in range(4):
            J[a, 3+i] = J[3+i, a] = cm[a]*k*v[i]; J[3+i, 3+i] += cm[a]*k
            for l in range(4): J[3+i, 3+l] += cm[a]*k*(k-1)*v[i]*v[l]
    J0 = np.diag(J).copy(); J = J-B@B.T; res = np.empty(7); res[:3] = ym-mean[:3]; res[3:] = mum*v-mean[3:]
    J2 = J[1:, 1:].copy(); d = np.sqrt(np.maximum(np.diag(J2), 1e-14*J0[1:])) if lam == 0 else np.sqrt(J0[1:]); 
    for i in range(6): J2[i] /= d; 
    for i in range(6): J2[:, i] /= d
    for i in range(6): J2[i, i] += 1e-13+lam
    a = np.zeros(7)
    if noe:   # e 방향 관측과 e 방향 자료를 쓰지 않음 (행: F_2,F_3,F_8, d_0,d_1,d_2)
        B[:, nT-3:] = 0.; K = np.zeros((6, 6)); K0 = J0[:6]; Jn = -(B@B.T)
        for a_ in range(3):
            k = KS[a_]; Jn[a_, a_] += cm[a_]
            for i in range(3):
                Jn[a_, 3+i] += cm[a_]*k*v[i]; Jn[3+i, a_] += cm[a_]*k*v[i]; Jn[3+i, 3+i] += cm[a_]*k
                for l in range(3): Jn[3+i, 3+l] += cm[a_]*k*(k-1)*v[i]*v[l]
        d = np.sqrt(K0)
        for i in range(6):
            for l in range(6): K[i, l] = Jn[i, l]/d[i]/d[l]
            K[i, i] += 1e-13+lam
        a[:6] = np.linalg.solve(K, res[:6]/d)/d; w = B.T@a; w[nT-3:] = 0.; return a, w
    a[1:] = np.linalg.solve(J2, res[1:]/d)/d; return a, B.T@a
LAM = np.array([0., 1e-2, 1e-4, 3e-2, 1., 0.]); NM = 6   # 승수 후보: 0,1 전체 관측, 2,3,4 e 방향 없이, 5 승수 0
@njit(cache=True)
def taylor(u0, u, hd, ss):
    """2차 테일러 (변수 z0,z1,z2,e): U(c) + sum |g_i| h_i + sum_{i<j} |H_ij| h_i h_j + .5 sum max(H_ii,0) h_i^2. ss: 방향별 몫"""
    e = u0[0, 1]
    for i in range(4): ss[i] = up(max(abs(u0[1+i, 0]), abs(u0[1+i, 1]))*hd[i])
    for q in range(10):
        i, l = HI[q]-1, HJ[q]-1; hh = up(hd[i]*hd[l])
        if i == l: ss[i] = up(ss[i]+up(.5*hh*max(u[5+q, 1], 0.)))
        else: t = up(.5*up(hh*max(abs(u[5+q, 0]), abs(u[5+q, 1])))); ss[i] = up(ss[i]+t); ss[l] = up(ss[l]+t)
    for i in range(4): e = up(e+ss[i])
    return e
@njit(cache=True)
def run(z0, h0, d, B, C, F, maxbox, tmax):
    """깊이 우선 분할. B: 상자 위(|e|<=d)의 상수, C: e = 0 에서의 상수 (같은 rho). 돌려줌: 상자 수, 통과(1) 여부, 최대 상계, 실패 상자."""
    S = np.empty((4000, 7)); S[0, :3] = z0; S[0, 3] = 0.; S[0, 4:] = h0; n = 1; nb = 0; mx = -INF; zh = np.zeros(3); hd = np.array([0., 0., 0., d]); nT = B[0].shape[0]
    while n:
        n -= 1; z = S[n, :4].copy(); h = S[n, 4:].copy(); nb += 1; b = INF; sc = h.copy(); hd[:3] = h
        if nb > maxbox or h.max() < 1e-9: return nb, 0, mx, np.concatenate((z[:3], h))
        if h.max() <= .12:
            st = 0; l0 = int(z[3]); best = INF; VB, VC = Vbox(z[:3], h, hd, B, C)
            for tr in range(NM):   # 부모가 쓴 것부터
                l = (l0+tr) % NM
                if l == 5: al = np.zeros(7); w = np.zeros(nT)
                else: al, w = duals(z[:3], *F, LAM[l], l >= 2)
                st, r, u = Ujet2(z[:3], h, al, w, 15, coef(w, B[0], B[1]), VB, *B)
                if st == 1: break
                if st == 0 and not (np.isfinite(u).all() and np.isfinite(VB).all() and np.isfinite(VC).all()): st = 2   # max/min 이 NaN 을 숨기지 않게
                b = INF; e0 = INF
                if st == 0:
                    lh = .5*math.log(r[0, 1]); lh = up(lh+1e-14*abs(lh)+1e-15); b = up(u[0, 1]+lh); ss = np.empty(4); s0, r0, u0 = Ujet2(z[:3], zh, al, w, 5, coef(w, C[0], C[1]), VC, *C)
                    if s0 == 0 and np.isfinite(u0).all():
                        q = up(taylor(u0, u, hd, ss)+lh)   # 로그 항은 상자 위의 최댓값
                        if q < b or not np.isfinite(b): b = q
                        if q < best: sc = ss[:3].copy(); z[3] = l
                        if r[0, 0] > 1e-12 and r0[0, 0] > 0:
                            c0 = jadd(u0, jsc(jlog(r0), .5, .5)); c1 = jadd(u, jsc(jlog(r), .5, .5)); e0 = c0[0, 1] if c0[0, 1]-c0[0, 0] < 1e-3 and r0[0, 0] > .02 else INF; q = taylor(c0, c1, hd, ss)
                            if q < b:
                                b = q
                                if q < best: sc = ss[:3].copy(); z[3] = l
                best = min(best, b)
                if b < 0 or (l == 0 and e0 > -5e-3 and e0 < INF): break
            if st == 1: continue
            b = best
            if b < 0: mx = max(mx, b); continue
            if not np.isfinite(sc.sum()): sc = h.copy()
        i = int(np.argmax(sc)); hh = h[i]/2*(1+1e-15)
        for sg in (-1, 1): S[n] = np.concatenate((z, h)); S[n, i] = z[i]+sg*h[i]/2; S[n, 4+i] = up(hh)+1e-15; n += 1   # 중심 z+-h/2 의 반올림(|z|<=1 이라 1.2e-16 이하)까지 덮어 자식의 합집합이 부모를 포함
    return nb, 1, mx, np.zeros(6)
def ia(x): return x[..., 0], x[..., 1]
def ejet(X, d):
    """[c0..cN, rho] -> 상자(|e|<=d)와 중심(e=0)의 E-제트 (값, 1차, 2차). 부동소수로 계산하고 상대 1e-13 만큼 넉넉히 넓힘. rho 는 E 마다 고정된 값으로 본다."""
    n = X.shape[-2]-2; B = np.zeros(X.shape[:-2]+(3, 2)); Z = B.copy(); a = [abs(X[..., i, :]).max(-1) for i in range(n+2)]; wd = lambda v, s, m: np.stack([v[..., 0]-s*(1+1e-13)-4e-16*m, v[..., 1]+s*(1+1e-13)+4e-16*m], -1)
    r0 = sum(a[i]*d**i for i in range(1, n+1)); r1 = sum(i*a[i]*d**(i-1) for i in range(2, n+1)); r2 = sum(i*(i-1)*a[i]*d**(i-2) for i in range(3, n+1)); m0 = a[0]+r0+a[n+1]; m1 = a[1]+r1; m2 = 2*a[2]+r2
    Z[..., 0, :] = wd(X[..., 0, :], a[n+1], m0); Z[..., 1, :] = X[..., 1, :]; Z[..., 2, :] = 2*X[..., 2, :]; B[..., 0, :] = wd(X[..., 0, :], r0+a[n+1], m0); B[..., 1, :] = wd(X[..., 1, :], r1, m1); B[..., 2, :] = wd(2*X[..., 2, :], r2, m2); return B, Z
def load(fn):
    D = dict(np.load(fn)); d = float(D['d']); E = {k: ejet(D[k], d) for k in ('T', 'M', 'm', 'nu', 'y', 'mu', 'base')}; pk = lambda i: (E['T'][i], E['M'][i], E['m'][i], E['nu'][i], D['c'], E['y'][i], E['mu'][i], D['A'], E['base'][i], D['logA'])
    md = lambda k: np.ascontiguousarray(D[k][..., 0, :].mean(-1)); F = (md('T'), md('M'), md('m'), md('nu'), np.ascontiguousarray(D['c'].mean(-1)), md('y'), float(md('mu'))); return pk(0), pk(1), F, D
def job(a):
    fn, i, c, h, maxbox = a; B, C, F, D = load(fn); R = math.sqrt(1-max(abs(c)-h, 0)**2)*1.000001; t = time.time(); return (i, c, h)+run(np.array([c, 0., 0.]), np.array([h, R, R]), float(D['d']), B, C, F, maxbox, 0.)+(time.time()-t,)
def bands(q1, q2, n):
    e = np.linspace(q1, q2, n+1); return [((e[i]+e[i+1])/2, np.nextafter((e[i+1]-e[i])/2*(1+1e-12)+1e-15, 1)) for i in range(n)]
if __name__ == '__main__':
    import multiprocessing as mp
    fn = sys.argv[1]; a, b, D = map(int, sys.argv[2:5]); np_ = int(sys.argv[5]) if len(sys.argv) > 5 else 10; nb = int(sys.argv[6]) if len(sys.argv) > 6 else 60; mb = int(sys.argv[7]) if len(sys.argv) > 7 else 1_000_000; t0 = time.time(); J = [(fn, i, c, h, mb) for i, (c, h) in enumerate(bands(a/D, b/D, nb))]
    with mp.get_context('spawn').Pool(np_) as P: R = sorted(P.imap_unordered(job, J, chunksize=1))
    bad = [r for r in R if not r[4]]; print('%s | q\' in [%d/%d, %d/%d] %d 띠: 상자 %d, 최대 상계 %.3e, %s, %.0fs (띠 최대 %.0fs)' % (str(dict(np.load(fn))['info']), a, D, b, D, nb, sum(r[3] for r in R), max(r[5] for r in R), '모두 통과' if not bad else '실패 %d 띠: %s' % (len(bad), [(round(r[1], 4), r[3], r[6]) for r in bad[:3]]), time.time()-t0, max(r[7] for r in R)))
