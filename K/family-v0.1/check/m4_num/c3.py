# (C3) of [E]: U0, U1, U2 as constrained suprema of the pair exponent T(E,y',k,h',l',rho').
# Variables x = (y', h', mu, rho') with l' = sqrt(p) mu + k rho'/r  (eq. (2.2) of [E]), so the constraints are a box.
from core import *

def dTheta(V, x):
    x = mpf(x); ax = abs(x)
    if ax <= 2*mp.sqrt(V): return x/(2*V), 1/(2*V)
    sq = mp.sqrt(x*x-4*V); z = 2/(ax+sq)
    return mp.sign(x)*z, (1-ax/sq)/(2*V)

class Pair:
    def __init__(s, M, d, k):
        p = d.p; k = mpf(k); s.M, s.d, s.k = M, d, k
        r = mp.sqrt(p-k*k); sp = mp.sqrt(p); s.r = r
        pts = [[mpf(1), mpf(0)], [k, r]]
        S = mp.matrix(6, 6)
        fun = [(0,None),(0,0),(0,1),(1,None),(1,0),(1,1)]
        for A_,(i,j) in enumerate(fun):
            for B_,(i2,j2) in enumerate(fun):
                x, x2 = pts[i], pts[i2]; q = x[0]*x2[0]+x[1]*x2[1]
                if j is None and j2 is None: v = M.x0(q)
                elif j is None: v = M.x1(q)*x[j2]
                elif j2 is None: v = M.x1(q)*x2[j]
                else: v = M.x2(q)*x2[j]*x[j2] + (M.x1(q) if j==j2 else 0)
                S[A_,B_] = v
        s.P = mp.inverse(S)
        s.D = mp.matrix(6, 4); s.D[1,0]=1; s.D[3,1]=1; s.D[4,2]=k; s.D[5,2]=r; s.D[4,3]=sp/r
        s.d0 = mp.matrix(6,1); s.d0[0] = d.E
        s.const = 1 + mp.log(p-k*k)/2 - mp.log(d.al - M.x1(k)**2)/2
        s.Qm = s.D.T*s.P*s.D; s.lin = s.D.T*s.P*s.d0; s.c0 = (s.d0.T*s.P*s.d0)[0]
        s.B, s.v = d.B, d.v
    def F(s, x):
        xv = mp.matrix(x)
        return s.const + Theta(s.B, x[0]) + Theta(s.v, x[2]) - (s.c0 + 2*(s.lin.T*xv)[0] + (xv.T*s.Qm*xv)[0])/2
    def grad_hess(s, x):
        xv = mp.matrix(x); g = -(s.lin + s.Qm*xv); H = -s.Qm.copy()
        a1,a2 = dTheta(s.B, x[0]); b1,b2 = dTheta(s.v, x[2])
        g[0] += a1; g[2] += b1; H[0,0] += a2; H[2,2] += b2
        return g, H
    def concave_cert(s):
        # sup of Hessian over all x is <= diag(1/(2B),0,1/(2v),0) - Qm ; negative definite => F strictly concave on R^4
        H = -s.Qm.copy(); H[0,0] += 1/(2*s.B); H[2,2] += 1/(2*s.v)
        ev = mp.eigsy(H, eigvals_only=True)
        return max(ev)
    def newton(s, x, free, it=80):
        x = list(x)
        for _ in range(it):
            g, H = s.grad_hess(x)
            if not free: break
            gf = mp.matrix([g[i] for i in free]); Hf = mp.matrix(len(free), len(free))
            for a_,i in enumerate(free):
                for b_,j in enumerate(free): Hf[a_,b_] = H[i,j]
            dx = mp.lu_solve(Hf, -gf)
            # damping: accept only if F increases
            F0 = s.F(x); lam = mpf(1)
            for _h in range(40):
                xn = list(x)
                for a_,i in enumerate(free): xn[i] = x[i] + lam*dx[a_]
                if s.F(xn) >= F0: break
                lam /= 2
            x = xn
            if mp.norm(dx)*lam < mpf(10)**(-mp.mp.dps//2): break
        return x
    def sup_box(s, sign_rho):
        """max over y' free, h'<=h, mu>=2 sqrt v, rho'*sign_rho >= 0.  sign_rho=-1 for U1, +1 for U2.
        Enumerate active sets; return best feasible candidate (exact max if concave_cert<0)."""
        d = s.d; best = None; tol = mpf(10)**(-mp.mp.dps//3)
        for ah in (0,1):
            for am in (0,1):
                for ar in (0,1):
                    x = [d.y, d.h, d.lam, mpf(0)]; free=[0]
                    if not ah: free.append(1)
                    if am: x[2] = 2*mp.sqrt(s.v)
                    else: free.append(2)
                    if not ar: free.append(3)
                    try: x = s.newton(x, sorted(free))
                    except ZeroDivisionError: continue
                    if x[1] > d.h+tol or x[2] < 2*mp.sqrt(s.v)-tol or x[3]*sign_rho < -tol: continue
                    g,_ = s.grad_hess(x)
                    if max(abs(g[i]) for i in free) > mpf(10)**(-mp.mp.dps//4): continue
                    val = s.F(x)
                    if best is None or val > best[0]: best = (val, x, (ah,am,ar))
        return best

def c_fun(M, d, h_, mu_):
    p = d.p; sp = mp.sqrt(p)
    S = mp.matrix([[d.X, d.al*sp],[d.al*sp, d.v*p + d.al]]); P = mp.inverse(S)
    dv = mp.matrix([h_, sp*mu_]); w = P*dv
    t1, t2 = dTheta(d.v, mu_)
    val = mpf(1)/2 + Theta(d.v, mu_) + mp.log(p/d.al)/2 - (dv.T*w)[0]/2
    g = [-w[0], t1 - sp*w[1]]
    H = [[-P[0,0], -sp*P[0,1]],[-sp*P[0,1], t2 - p*P[1,1]]]
    return val, g, H

def U0_at(M, d, k, start=None):
    """sup over y',h',mu (rho'=0) with c(h',mu)>=0, mu>=2 sqrt v, at fixed k. Returns (value, x, theta, info)."""
    s = Pair(M, d, k)
    # unconstrained
    x = s.newton([d.y, d.h, d.lam, mpf(0)], [0,1,2])
    cv,_,_ = c_fun(M, d, x[1], x[2])
    if cv >= 0 and x[2] >= 2*mp.sqrt(d.v): return s.F(x), x, mpf(0), 'interior'
    # on c = 0: Newton on (y',h',mu,theta)
    if start is None:
        x = [d.y, d.h, d.lam, mpf(0)]; g,_ = s.grad_hess(x); th = g[1]/d.b0
    else: x, th = list(start[0]), start[1]
    for _ in range(100):
        g, H = s.grad_hess(x); cv, cg, cH = c_fun(M, d, x[1], x[2])
        Jm = mp.matrix(4,4); rhs = mp.matrix(4,1)
        idx = [0,1,2]
        for a_,i in enumerate(idx):
            for b_,j in enumerate(idx): Jm[a_,b_] = H[i,j]
        for a_ in (1,2):
            for b_ in (1,2): Jm[a_,b_] += th*cH[a_-1][b_-1]
            Jm[a_,3] = cg[a_-1]; Jm[3,a_] = cg[a_-1]
        rhs[0] = -g[0]; rhs[1] = -(g[1]+th*cg[0]); rhs[2] = -(g[2]+th*cg[1]); rhs[3] = -cv
        dx = mp.lu_solve(Jm, rhs)
        x = [x[0]+dx[0], x[1]+dx[1], x[2]+dx[2], mpf(0)]; th += dx[3]
        if mp.norm(dx) < mpf(10)**(-mp.mp.dps//2): break
    info = 'boundary' + ('' if th >= 0 else ' THETA<0') + ('' if x[2] >= 2*mp.sqrt(d.v) else ' MU<edge')
    return s.F(x), x, th, info
