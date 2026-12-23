"""Thresholds of Section 7: E_low (Delta), E_M (second moment with M and both spectral profiles fixed), E_tr (typical neighbours), E_d = E_c. Floating point."""
import re, sys, numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.optimize import minimize, brentq, minimize_scalar
from multiprocessing import Pool
from lower_marks import low, parts
from typical_neighbours import T, ydat, M
n_ = 1500; th = (np.arange(n_)+.5)*np.pi/n_; X = 2*np.cos(th); W = 2*np.sin(th)**2/n_
class PM:
    def __init__(s, co, E):
        a, y = ydat(co, E); c = co[2]; s.co, s.y, s.g = co, y, np.sqrt(c/2); s.Ar = a-2*c; s.a = y[2]/s.g; sg = s.Ar/a; z = np.exp(1j*th); s.f = sg/abs(1-s.a*z+(1-sg)*z*z)**2; s.sub = s.a < 2-sg
        s.v = (W*s.f*X*X).sum()-s.a**2; s.chk = abs((W*s.f).sum()-1)+abs((W*s.f*X).sum()-s.a); s.B = np.array([np.ones_like(X), X, X*X])
    def theta(s, t):
        q, t1, t2 = t; r2 = 1-q*q; r = np.sqrt(r2); R = {k: v for k, v in s.co.items() if k > 2}; ks = list(R); x1 = sum(k*v*q**(k-1) for k, v in R.items()); g = s.g
        p = -2*g*(t1-s.a*q)/r; nn = 4*g*g*s.v-p*p; zz = 4*g*g*(t2-2*s.a*t1+s.a**2*q); cp = zz+q*p*p; A = s.Ar
        S = np.diag([R[k]*(1+q**k) for k in ks]+[sum(v*(k+k*(k-1)*q**(k-2)*r2-k*q**k) for k, v in R.items())]).astype(float); cr = [R[k]*k*q**(k-1)*r for k in ks]; S[-1, :-1] = cr; S[:-1, -1] = cr
        w = np.array([s.y[k] for k in ks]+[p]); return -.5*np.log(1-(x1/A)**2)-.5*((nn+cp)/(A+x1)+(nn-cp)/(A-x1))-w@np.linalg.solve(S, w)+sum(s.y[k]**2/R[k] for k in ks)+4*g*g*s.v/A
    def at(s, q, l):
        def psi(l0): w = s.f*(l0+l[0]*X+l[1]*X*X); return 2*w/(1+np.sqrt(1+4*w*w))
        b = 1.
        while (W*s.f*psi(b)).sum() < q or (W*s.f*psi(-b)).sum() > q:
            b *= 3
            if b > 1e7: return -9.
        l0 = brentq(lambda z: (W*s.f*psi(z)).sum()-q, -b, b, xtol=1e-13); ps = psi(l0); t = s.B@(W*s.f*ps); v = .5*(W*np.log1p(-ps*ps)).sum()+s.theta(t); return v if np.isfinite(v) else -9.
    def best(s, q):
        o = [minimize(lambda l: -s.at(q, l), z, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-13, maxiter=500)) for z in ((0., 0.), (.3, .1))]; return -min(r.fun for r in o)
QS = np.r_[np.arange(.05, .96, .05)]
def EM(co, lo, hi):
    def top(E): s = PM(co, E); v = [s.best(q) for q in QS]; i = int(np.argmax(v)); return max(v[i], *(s.best(q) for q in (QS[i]-.017, QS[i]+.017))) if .9 > QS[i] > .06 else v[i]
    if top(hi) < 0: return hi
    for _ in range(7):
        m = (lo+hi)/2
        if top(m) < 0: lo = m
        else: hi = m
    return lo
def Tq(co, E, q):
    f = lambda r: float(T(co, E, M(q), M(r))); g = np.linspace(q*q+1e-3, min(.995, q+.45*(1-q)+.1), 13); v = [f(r) for r in g]; i = int(np.argmin(v)); return minimize_scalar(f, bounds=(g[max(i-1, 0)], g[min(i+1, 12)]), method='bounded', options=dict(xatol=1e-6)).fun
def Etr(co, lo, hi):
    c = {k: M(repr(round(v, 9))) for k, v in co.items()}; top = lambda E: max(Tq(c, M(E), q) for q in np.arange(.06, .95, .04))
    for _ in range(9):
        m = (lo+hi)/2
        if top(m) < 0: lo = m
        else: hi = m
    return lo
def Ed(co): return brentq(lambda E: max(float(T(c, M(E), M(q), M(q))) for c in [{k: M(repr(round(v, 9))) for k, v in co.items()}] for q in np.arange(.06, .95, .01)), low(co)[0], low(co)[0]+.2, xtol=1e-5)
def job(a):
    kind, co = a; e0 = low(co)[0]
    if kind == 'M':
        s = PM(co, e0); v = s.best(.4); L, K = parts(co, .4); return kind, co, EM(co, e0, e0+.06), v, L+e0*e0*K, s.chk
    ed = Ed(co); return kind, co, Etr(co, e0, ed+.03), ed, e0, 0
if __name__ == '__main__':
    J = [{2: .6, 3: .36, 8: .04}, {2: .5, 3: .45, 12: .05}, {2: .3, 3: .56, 20: .14}, {2: .3, 4: .63, 20: .07}]
    with Pool() as P:
        for r in P.imap_unordered(job, [(k, c) for c in J for k in 'MT'], 1):
            if r[0] == 'M': print(r[1], 'E_M %.4f' % r[2], '| q=.4  at E_low: M fixed %.6f <= Delta %.6f | profile check %.1e' % r[3:], flush=True)
            else: print(r[1], 'E_tr %.4f | E_d %.4f | E_low %.4f' % r[2:5], flush=True)
