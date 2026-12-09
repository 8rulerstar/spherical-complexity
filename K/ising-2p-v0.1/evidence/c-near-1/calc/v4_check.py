# v4 gaps 검산: (1) K_2 유한 N/극한 구조 [sympy], (2) c=1 에서 n_+(q) 기울기 [수치]
import sympy as sp, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import norm

print("== (1) K_2 구조 ==")
q, N = sp.symbols('q N', real=True)
wp, wm = (1+q)/2, (1-q)/2
sig = {0: 1, 1: -1}; w = {0: wp, 1: wm}
def Kk(xi1, xi2_1, xip, xipp):
    # SM 1절 극한 공분산, 좌표 (h+,h-,h'+,h'-)
    K = sp.zeros(4, 4)
    for a in range(2):
        for b_ in range(2):
            K[a, b_] = (w[a]*xi1 if a == b_ else 0) + w[a]*w[b_]*xi2_1
            K[2+a, 2+b_] = K[a, b_]
            K[a, 2+b_] = (sig[a]*w[a]*xip if a == b_ else 0) + sig[a]*sig[b_]*w[a]*w[b_]*xipp
            K[2+b_, a] = K[a, 2+b_]
    return sp.simplify(K)
K2 = Kk(1, 1, q, 1)
ap, am, bp, bm = sp.symbols('a_p a_m b_p b_m')
l = sp.Matrix([ap, am, bp, bm])
A, Ap, B, Bp = ap+bp, am+bm, ap-bp, am-bm
mp, mm = N*wp, N*wm
finite = (2*mp*(mp-1)*A**2 + 2*mm*(mm-1)*Ap**2 + mp*mm*(B+Bp)**2)/N**2
lim = sp.limit(finite, N, sp.oo)
print("극한 이차형식 - l^T K2 l =", sp.simplify(sp.expand(lim - (l.T*K2*l)[0])))
print("유한N - 극한 =", sp.factor(sp.simplify(finite - lim)))
v = sp.Matrix([1, -1, -1, 1]); print("K2 v =", sp.simplify(K2*v).T)
al, be = sp.symbols('alpha beta')
s = sp.Matrix([al, be, al, be])
print("K2 (al,be,al,be) =", sp.simplify(K2*s).T, " (기대: 4w+^2 al, 4w-^2 be)")
K20 = K2.subs(q, 0); print("K2(0) u1 =", (K20*sp.Matrix([1,1,0,0])).T)
p = sp.symbols('p', positive=True)
Kp0 = Kk(p/2, p*(p-1)/2, 0, 0).subs(q, 0)
print("Kp(0) u1 =", sp.simplify(Kp0*sp.Matrix([1,1,0,0])).T, " (기대 p^2/4)")

print("== (2) c=1 기울기 ==")
def mom(u, r, lam):
    s2 = 1-r*r; sd = np.sqrt(s2)
    def inner(g1):
        m = r*g1 + lam*s2; al_ = (m+u)/sd
        P = norm.cdf(al_); E2 = m*P + sd*norm.pdf(al_)
        base = np.exp(lam*g1 + lam*r*g1 + lam*lam*s2/2)*norm.pdf(g1)
        return base*P, base*E2
    f = lambda k: quad(lambda g: inner(g)[0]*g**k, -u, np.inf, epsabs=1e-14, epsrel=1e-13)[0]
    Z = f(0); E1 = f(1)/Z; V = f(2)/Z
    C = quad(lambda g: inner(g)[1]*g, -u, np.inf, epsabs=1e-14, epsrel=1e-13)[0]/Z
    return E1, V, C
def lamstar(u, r):
    return brentq(lambda L: mom(u, r, L)[0], -8, 0, xtol=1e-14)
def n_plus(qq, e, b=0.0):
    wP, wM = (1+qq)/2, (1-qq)/2
    def foc(x):
        mP, mM = 2*e + x/(2*wP), 2*e - x/(2*wM)
        return (-mP/(4*wP) - lamstar(mP-b, qq)) - (-mM/(4*wM) - lamstar(mM-b, -qq))
    x = 0.0 if qq == 0 else brentq(foc, -0.5, 0.5, xtol=1e-13)
    mP, mM = 2*e + x/(2*wP), 2*e - x/(2*wM)
    _, VP, CP = mom(mP-b, qq, lamstar(mP-b, qq))
    _, VM, CM = mom(mM-b, -qq, lamstar(mM-b, -qq))
    ms = (VP+CP)/2 + wM/(2*wP)*(VM-CM)
    return (2-mP)/ms, mP, ms
def Vt(u):
    t = brentq(lambda t: t + norm.pdf(t)/norm.cdf(t) - u, -30, 30, xtol=1e-14)
    s_ = norm.pdf(t)/norm.cdf(t); return 1 - s_*u
for e in [0.6721329759, 0.6, 0.5]:
    V = Vt(2*e)
    n0, m0, ms0 = n_plus(0.0, e)
    for h in [2e-3, 1e-3]:
        sl = (n_plus(h, e)[0] - n_plus(-h, e)[0])/(2*h)
        print(f"e={e} h={h}: n(0)={n0:.10f} (2-2e)/V={(2-2*e)/V:.10f}  m*(0)={ms0:.10f} V={V:.10f}  "
              f"dn/dq={sl:.8f}  닫힌식={-(2*e/(2-V)+(2-2*e)*(V-1)/V):.8f}")
