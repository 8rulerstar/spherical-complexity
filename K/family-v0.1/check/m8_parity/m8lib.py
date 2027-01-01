"""m8 심사용 독립 구현. [E] (32-energy-exponent) 의 식 (1.2), (1.3), (2.1) 과 공분산 식 (3.3) 만으로 L1 을 계산한다.
x1_parity 의 스크립트와 identities.py 를 불러 쓰지 않는다."""
from mpmath import mp, mpf, matrix, log, sqrt, lu_solve, det, exp
class Xi:
    """xi(q) = ((1-rho)/a) q^a + (rho/b) q^b, xi'(1) = 1."""
    def __init__(s, a, b, rho):
        s.a, s.b, s.rho = a, b, mpf(rho)
    def d(s, j, q):
        r = mpf(0)
        for k, c in ((s.a, (1 - s.rho) / s.a), (s.b, s.rho / s.b)):
            for i in range(j): c = c * (k - i)
            r += c * q ** (k - j)
        return r
def theta(V, x):
    """semicircle (variance V) log potential, x > 2 sqrt V branch written through the smaller root."""
    x = abs(x)
    if x <= 2 * sqrt(V): return x * x / (4 * V) - mpf(1) / 2 + log(V) / 2
    t = (x - sqrt(x * x - 4 * V)) / (2 * V)
    return V * t * t / 2 - log(t)
def data(xi, p):
    """[E] (1.2), (1.3), (3.1)."""
    a1, v, X, X1, B = xi.d(1, p), xi.d(2, p), xi.d(0, p), xi.d(0, mpf(1)), xi.d(2, mpf(1))
    th = X / (p * a1)
    F = lambda u: -log(u) - (1 - u) - th * (1 - u) ** 2 / u
    lo, hi = mpf(10) ** -12, th / (1 - th)
    for _ in range(int(mp.prec) + 20):
        c = (lo + hi) / 2
        if F(c) < 0: lo = c
        else: hi = c
    u = (lo + hi) / 2
    t = sqrt(p * u / a1); m = (1 - p) / ((1 - a1) * t); be = (t - m) / (1 - p); b0 = (1 - u) / (a1 * t)
    E = b0 * X + be * (X1 - X) + m
    T = log(t / m) / 2 - be / 2 * (be * (X1 - X) + m - a1 * t)
    return dict(u=u, t=t, m=m, be=be, b0=b0, E=E, T=T, h=b0 * X + a1 * t, la=1 / t + v * t, v=v, B=B, n=m * sqrt(B), a1=a1)
def dot(x, y): return sum((s * t for s, t in zip(x, y)), mpf(0))
def cov(xi, F, G):
    """N Cov( c f(x) + w.grad f(x), d f(y) + z.grad f(y) ), [E] (3.3)."""
    (x, c, w), (y, d, z) = F, G
    q = dot(x, y); x0, x1, x2 = xi.d(0, q), xi.d(1, q), xi.d(2, q)
    return c * d * x0 + c * x1 * dot(z, x) + d * x1 * dot(w, y) + x1 * dot(w, z) + x2 * dot(w, y) * dot(z, x)
def Kexp(xi, pts, vals, mus):
    """[E] (2.1). Points span the coordinate space, grad f(x_i) = mu_i x_i."""
    n = len(pts); dim = len(pts[0]); F = []; d = []
    for i, x in enumerate(pts):
        F.append((x, mpf(1), [mpf(0)] * dim)); d.append(vals[i])
        for j in range(dim):
            F.append((x, mpf(0), [mpf(int(j == k)) for k in range(dim)])); d.append(mus[i] * x[j])
    S = matrix(len(F))
    for i in range(len(F)):
        for j in range(i, len(F)):
            S[i, j] = cov(xi, F[i], F[j]); S[j, i] = S[i, j]
    dv = matrix(d); Q = (dv.T * lu_solve(S, dv))[0]
    G = matrix(n); A = matrix(n)
    for i in range(n):
        for j in range(n):
            G[i, j] = dot(pts[i], pts[j]); A[i, j] = xi.d(1, G[i, j])
    return mpf(n) / 2 + sum(theta(xi.d(2, dot(x, x)), m_) for x, m_ in zip(pts, mus)) + log(det(G)) / 2 - log(det(A)) / 2 - Q / 2
def L1_def(xi, p, D, sg, sign=-1):
    """L1(q) at q = sign * p * sqrt(1-sg), from the definition: pair exponent minus 2 c(h, lambda)."""
    sg = mpf(sg); x = sqrt(1 - sg); sp = sqrt(p)
    pts = [[sp, mpf(0)], [sign * x * sp, sp * sqrt(sg)]]
    return Kexp(xi, pts, [D['h'], D['h']], [D['la'], D['la']]) - 2 * Kexp(xi, [[sp]], [D['h']], [D['la']])
def setdps(b, eps, extra=60, mult=3):
    mp.dps = int(mult * float(eps) * b / 2.302) + extra
def find_eps(a, b, rho):
    """near branch: eps_T (T = 0) and eps_1 (n = 1), by bisection in xx = eps sqrt(b). Returns (eps_T, eps_1) or None."""
    mp.dps = 40; xi = Xi(a, b, rho); sb = sqrt(mpf(b))
    fn = lambda xx: data(xi, 1 - xx / sb)
    grid = [mpf(i) / 200 for i in range(4, 800)]
    vals = [(xx, fn(xx)) for xx in grid]
    ok = [xx for xx, D in vals if D['T'] > 0 and D['n'] < 1 and D['t'] ** 2 * D['v'] < 1]
    if not ok: return None
    # largest connected run ending where n crosses 1
    lo, hi = ok[0], ok[-1]
    def bis(f, l, h):
        for _ in range(50):
            c = (l + h) / 2
            if f(c): h = c
            else: l = c
        return l, h
    if lo > grid[0]:
        l, h = bis(lambda xx: fn(xx)['T'] > 0, lo - mpf(1) / 200, lo); lo = h
    l, h = bis(lambda xx: fn(xx)['n'] >= 1, hi, hi + mpf(1) / 200); hi = l
    return lo / sb, hi / sb, len(ok), [float(xx) for xx in ok[:1] + ok[-1:]]
