# Independent implementation from [E] (32-energy-exponent sections/formula.tex, exponents.tex, criterion.tex)
# and the formulas in the 33-family manuscript. mpmath only.
import mpmath as mp
mp.mp.dps = 60
mpf = mp.mpf

class Model:
    def __init__(s, a, rho, b):
        s.a, s.rho, s.b = mpf(a), mpf(rho), mpf(b)
        s.ca = (1 - s.rho) / s.a; s.cb = s.rho / s.b
        s.B = s.x2(1)
    def x0(s, q): q = mpf(q); return s.ca * q**s.a + s.cb * q**s.b
    def x1(s, q): q = mpf(q); return s.ca * s.a * q**(s.a-1) + s.rho * q**(s.b-1)
    def x2(s, q): q = mpf(q); return s.ca*s.a*(s.a-1)*q**(s.a-2) + s.rho*(s.b-1)*q**(s.b-2)
    def x3(s, q): q = mpf(q); return s.ca*s.a*(s.a-1)*(s.a-2)*q**(s.a-3) + s.rho*(s.b-1)*(s.b-2)*q**(s.b-3)

def solve_u(theta):
    # unique zero in (0,1) of F(u) = -log u - (1-u) - theta (1-u)^2/u ; F increases on (0, th/(1-th)), F(1)=0
    F = lambda u: -mp.log(u) - (1-u) - theta*(1-u)**2/u
    hi = theta/(1-theta)      # F(hi) > 0
    lo = hi
    while F(lo) > 0: lo /= 2
    for _ in range(int(mp.mp.prec) + 10):
        mid = (lo+hi)/2
        if F(mid) > 0: hi = mid
        else: lo = mid
    return (lo+hi)/2

class D: pass

def data(M, p):
    p = mpf(p); d = D(); d.p = p; d.M = M
    d.X = M.x0(p); d.al = M.x1(p); d.v = M.x2(p); d.X1 = M.x0(1); d.B = M.B
    d.theta = d.X/(p*d.al)
    d.u = solve_u(d.theta)
    d.t = mp.sqrt(p*d.u/d.al)
    d.m = (1-p)/((1-d.al)*d.t)
    d.beta = (d.t-d.m)/(1-p)
    d.b0 = (1-d.u)/(d.al*d.t)
    d.E = d.b0*d.X + d.beta*(d.X1-d.X) + d.m
    d.T = mp.log(d.t/d.m)/2 - d.beta/2*(d.beta*(d.X1-d.X) + d.m - d.al*d.t)
    d.h = d.b0*d.X + d.al*d.t
    d.lam = 1/d.t + d.v*d.t
    d.y = 1/d.m + d.B*d.m
    d.n = d.m*mp.sqrt(d.B)
    d.eps = 1-p; d.R = M.b*d.eps
    d.t2v = d.t**2*d.v
    return d

def Theta(V, x):
    x = abs(mpf(x))
    if x <= 2*mp.sqrt(V):
        return x*x/(4*V) - mpf(1)/2 + mp.log(V)/2
    z = 2/(x + mp.sqrt(x*x - 4*V))      # smaller root of V z^2 - x z + 1 = 0
    return V*z*z/2 - mp.log(z)

def Kexp(M, pts, vals, grads, mus):
    """Exponent (2.1) of [E]. pts: list of vectors (lists) in R^d, d = len(pts), linearly independent.
    vals[i] = f(x_i); grads[i] = vector in R^d, the component of grad f(x_i) in the span; mus[i] multiplier."""
    nP = len(pts); dim = len(pts[0])
    dot = lambda x, y: mp.fsum(xi*yi for xi, yi in zip(x, y))
    # functionals: (i, None) value ; (i, j) derivative along coordinate e_j
    fun = []
    for i in range(nP):
        fun.append((i, None))
        for j in range(dim): fun.append((i, j))
    nf = len(fun)
    S = mp.matrix(nf, nf); dvec = mp.matrix(nf, 1)
    for A_, (i, j) in enumerate(fun):
        dvec[A_] = vals[i] if j is None else grads[i][j]
        for B_, (i2, j2) in enumerate(fun):
            if B_ < A_: S[A_, B_] = S[B_, A_]; continue
            x, x2 = pts[i], pts[i2]; q = dot(x, x2)
            if j is None and j2 is None: val = M.x0(q)
            elif j is None: val = M.x1(q)*x[j2]              # E f(x) d_{j2} f(x2) = xi'(q) x_{j2}
            elif j2 is None: val = M.x1(q)*x2[j]
            else: val = M.x2(q)*x2[j]*x[j2] + (M.x1(q) if j == j2 else 0)
            S[A_, B_] = val
    G = mp.matrix(nP, nP); G1 = mp.matrix(nP, nP)
    for i in range(nP):
        for k in range(nP):
            G[i, k] = dot(pts[i], pts[k]); G1[i, k] = M.x1(G[i, k])
    sol = mp.lu_solve(S, dvec)
    quad = mp.fsum(dvec[i]*sol[i] for i in range(nf))
    th = mp.fsum(Theta(M.x2(G[i, i]), mus[i]) for i in range(nP))
    return mpf(nP)/2 + th + mp.log(mp.det(G))/2 - mp.log(mp.det(G1))/2 - quad/2

def c1pt(M, p, h, lam):
    p = mpf(p); sp = mp.sqrt(p)
    return Kexp(M, [[sp]], [h], [[lam*sp]], [lam])

def T6(M, p, E, y, k, h, l, rho):
    p = mpf(p); k = mpf(k); sp = mp.sqrt(p); r = mp.sqrt(p - k*k)
    tau = [mpf(1), mpf(0)]; z = [k, r]
    xh = [r/sp, -k/sp]
    gz = [l*z[0]/sp + rho*xh[0], l*z[1]/sp + rho*xh[1]]
    mu = (r*l/sp - k*rho/sp)/r
    return Kexp(M, [tau, z], [E, h], [[y, mpf(0)], gz], [y, mu]), mu

def L1(M, d, q):
    p = d.p; q = mpf(q); sp = mp.sqrt(p)
    z = [sp, mpf(0)]; z2 = [q/sp, mp.sqrt(p - q*q/p)]
    K = Kexp(M, [z, z2], [d.h, d.h], [[d.lam*c for c in z], [d.lam*c for c in z2]], [d.lam, d.lam])
    return K - 2*c1pt(M, p, d.h, d.lam)

def L2(M, d, q, base=None):
    p = d.p; q = mpf(q); sp = mp.sqrt(p)
    z = [sp, mpf(0), mpf(0)]
    r = mp.sqrt(1 - p)                       # tau = z*(p/p) + r e : tau.z = p => tau = (sp, r, 0)
    tau = [sp, r, mpf(0)]
    c2 = (q - p)/r                           # tau'.tau = p + r*c2 = q
    tau2 = [sp, c2, mp.sqrt(r*r - c2*c2)]
    K = Kexp(M, [z, tau, tau2], [d.h, d.E, d.E],
             [[d.lam*c for c in z], [d.y*c for c in tau], [d.y*c for c in tau2]], [d.lam, d.y, d.y])
    if base is None:
        base = 2*T6(M, p, d.E, d.y, p, d.h, sp*d.lam, 0)[0] - c1pt(M, p, d.h, d.lam)
    return K - base

def L2base(M, d):
    return 2*T6(M, d.p, d.E, d.y, d.p, d.h, mp.sqrt(d.p)*d.lam, 0)[0] - c1pt(M, d.p, d.h, d.lam)

def sigma_tau(M, d):
    # (4.1) of [E]; N E[d_e^2 f(tau) l] computed from the covariance, e = unit vector in span orthogonal to tau, z = p tau + r e
    p = d.p; r2 = p - p*p
    w_ = d.m/(1-p); s_ = d.beta + w_
    cov = (d.b0 - d.beta)*d.v*r2 + 2*d.v*r2*(d.t/p + s_)     # omega_z.tau = 0, e.omega_z = r (t/p + s)
    return cov - d.y + d.m*(d.B - d.v**2*(p - p*p)/(d.al - d.al**2))

def find_p(M, f, lo, hi, it=200):
    # bisection for f(p)=0 with sign change on [lo,hi]
    flo = f(lo)
    for _ in range(it):
        mid = (lo+hi)/2; fm = f(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return (lo+hi)/2

def ua(a):
    return solve_u(1/mpf(a))

def set_dps_for(b, p, extra=50):
    # p^b ~ exp(-R) enters the covariance of the degree-b part on S_p; need digits ~ 2R/ln10 + extra
    R = float(b)*(1-float(p))
    mp.mp.dps = int(2*R/2.302585) + extra
    return mp.mp.dps
