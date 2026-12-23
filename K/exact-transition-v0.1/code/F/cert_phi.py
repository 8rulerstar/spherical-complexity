# modelB/mk.py 가 ../cert_phi.py 에서 만든 사본. 직접 고치지 말 것
"""원고 정리 1.2 의 Phi(E1) > 0 의 구간 인증 (A 모형). 귀무 P(xi,b) 의 상한은 Crisanti-Sommers 1RSB 시험함수, 심은 쪽 P(zeta_q,b) 의 하한은 원고 6절의 쌍대(x0 = 1_[t0,1] 에서의 선형화).
Phi >= .5 log(1-q^2) + b m_E(q) + P(x0) + min(0, inf a(u)) - P_1(xi,b),  2 a(u) = h(u) - h(t0).
u = t0 근방: h 는 C^1 이고 h'' >= c > 0 이면 h(u)-h(t0) >= -h'(t0)^2/(2c). 나머지는 적응 분할(평균값 형식), u 가 1 근처면 log 항을 버리지 않고 -log(1-u) 의 단조성을 쓴다.
사용: cert_phi.py E1"""
import sys, time, math, numpy as np, mpmath as mp
from mpmath import iv
from fractions import Fraction as Fr
from scipy.optimize import minimize
iv.dps = 40; mp.mp.dps = 40; I = lambda f: iv.mpf(Fr(f).numerator)/Fr(f).denominator; lo = lambda x: mp.mpf(x.a); hi = lambda x: mp.mpf(x.b)
from mdl import XI as CO, PHI0
def fns(co, L):
    xi = lambda t: sum(c*t**k for k, c in co.items()); x1 = lambda t: sum(c*k*t**(k-1) for k, c in co.items()); return xi, x1
def null1(xi, b, q1, m, L):   # x = m on [0,q1), 1 on [q1,1]
    D = 1-q1; return (b*b*(m*(xi(q1)-xi(q1*0))+xi(q1*0+1)-xi(q1))+L((D+m*q1)/D)/m+L(D))/2
def parts(co, q):
    x1, = (lambda t: sum(c*k*t**(k-1) for k, c in co.items())),; A = sum(c*k for k, c in co.items()); p = 1-q*q; z = lambda t: sum(c*((q*q+p*t)**k) for k, c in co.items())-x1(q)**2/A*p*t; z1 = lambda t: p*sum(c*k*(q*q+p*t)**(k-1) for k, c in co.items())-x1(q)**2/A*p; z2 = lambda t: p*p*sum(c*k*(k-1)*(q*q+p*t)**(k-2) for k, c in co.items()); return z, z1, z2
def mE(co, E, q):   # 벌크: mu = 최대점. beta = bh E, delta = dh E
    x0 = sum(co.values()); A = sum(c*k for k, c in co.items()); B = sum(c*k*(k-1) for k, c in co.items()); bh = 1/(x0+A*A/(B-A)); dh = A*bh/(B-A); xi, x1 = fns(co, None); return E*(bh*xi(q)+dh*q*x1(q))
def fl(E, p):   # 부동소수 목적함수
    b, q, t0, q1, m = p; co = {k: float(c) for k, c in CO.items()}
    if not (.3 < b < 3 and .02 < q < .95 and 0 < t0 < .95 and 0 < q1 < .98 and 0 < m < 1): return 9., None
    z, z1, z2 = parts(co, q); P0 = .5*(b*b*(z(1.)-z(t0))+t0/(1-t0)+math.log(1-t0)); xi, _ = fns(co, None); return .5*math.log(1-q*q)+b*mE(co, E, q)+P0-null1(xi, b, q1, m, math.log), None
def h_(co, b, q, t0, u, L):
    z, z1, z2 = parts(co, q); return -b*b*z(u)+np.where(u <= t0, u*u/2/(1-t0)**2, t0**2/2/(1-t0)**2+(t0/(1-t0)**2-1/(1-t0))*(u-t0)-np.log((1-u)/(1-t0)))
def optimum(E):
    """b, q 에 대해 최대, (t0 최소, q1 m 최소) 를 뉴턴 없이 중첩 최적화. inf a 의 위반은 벌점."""
    co = {k: float(c) for k, c in CO.items()}; U = np.r_[np.linspace(0, .99, 4000), 1-np.geomspace(1e-2, 1e-6, 200)]; st = {}
    def inner(b, q):
        z, z1, _ = parts(co, q); f = lambda t: -b*b*z1(t)+t/(1-t)**2; g = np.linspace(1e-4, .9, 400); v = f(g); j = [i for i in range(399) if v[i] < 0 <= v[i+1]]; best = None
        from scipy.optimize import brentq
        for i in j:
            t0 = brentq(f, g[i], g[i+1], xtol=1e-15); viol = min(0, (h_(co, b, q, t0, U, None)-h_(co, b, q, t0, np.array(t0), None)).min())
            if best is None or viol > best[1]: best = (t0, viol)
        xi, _ = fns(co, None); r = min((minimize(lambda p: null1(xi, b, 1/(1+math.exp(-p[0])), 1/(1+math.exp(-p[1])), math.log) if max(abs(p)) < 30 else 9., s0, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-15, maxiter=600)) for s0 in ([st['n']] if 'n' in st else [])+[np.array([0., 0.]), np.array([1., -1.])]), key=lambda r: r.fun); st['n'] = r.x; return best, [1/(1+math.exp(-v)) for v in r.x], r.fun
    def F(p):
        if not (.3 < p[0] < 3 and .05 < p[1] < .95): return 9.
        t, n, Pn = inner(*p)
        if t is None: return 9.
        v = fl(E, (p[0], p[1], t[0], n[0], n[1]))[0]; F.last = (p[0], p[1], t[0], *n), t[1], v; return -(v+(t[1]/2 if t[1] < -1e-10 else 0))
    r = min((minimize(F, s, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-13, maxiter=300)) for s in PHI0), key=lambda r: r.fun); F(r.x); return F.last
def certify(E, p, rat=10**8):
    b, q, t0, q1, m = [I(Fr(round(x*rat), rat)) for x in p]; E = I(E); co = {k: I(c) for k, c in CO.items()}; L = iv.log; z, z1, z2 = parts(co, q); xi, _ = fns(co, None)
    B, A = I(sum(c*k*(k-1) for k, c in CO.items())), I(sum(c*k for k, c in CO.items()))
    base = L(1-q*q)/2+b*mE(co, E, q)+(b*b*(z(iv.mpf(1))-z(t0))+t0/(1-t0)+L(1-t0))/2-null1(xi, b, q1, m, L)
    s = 1/(1-t0); hp = -b*b*z1(t0)+t0*s*s; h1 = lambda u: -b*b*z1(u)+(u*s*s if hi(u) <= lo(t0) else t0*s*s-s+1/(1-u)); h2 = lambda u: -b*b*z2(u)+(s*s if hi(u) <= lo(t0) else 1/(1-u)**2)
    hh = lambda u: -b*b*z(u)+(u*u*s*s/2 if hi(u) <= lo(t0) else t0*t0*s*s/2+(t0*s*s-s)*(u-t0)-L((1-u)*s)); h0 = -b*b*z(t0)+t0*t0*s*s/2
    dl = mp.mpf('0.04'); c = mp.mpf(-1)
    while not c > 0:   # t0 근방에서 h'' >= c > 0 인 폭을 찾음
        dl /= 2; assert dl > mp.mpf(10)**-5, ('t0 근방 볼록성 실패', c); a0, w0 = lo(t0)-dl, hi(t0)-lo(t0)+2*dl; cs = []
        for i in range(64): w = iv.mpf([a0+w0*i/64, a0+w0*(i+1)/64]); r = 1/(1-w)**2; cs.append(lo(-b*b*z2(w)+iv.mpf([min(lo(s*s), lo(r)), max(hi(s*s), hi(r))])))
        c = min(cs)
    certify.dl, certify.c = dl, c
    worst = lo(-hp*hp/(2*iv.mpf(c))); st = [(mp.mpf(0), lo(t0)-dl), (a0+w0, mp.mpf(1))]; assert a0+w0 > hi(t0) and a0 < lo(t0); n = 0; eps = mp.mpf(10)**-9
    while st:
        a, d = st.pop(); n += 1; assert n < 200000, '분할 과다'
        u = iv.mpf([a, d]); c0 = (a+d)/2
        if d == 1:   # -log((1-u)s) 는 u 에 증가: u >= a 에서의 값으로 아래로
            v = lo(-b*b*z(u)+t0*t0*s*s/2+iv.mpf([min(lo((t0*s*s-s)*(u-t0)), lo((t0*s*s-s)*(iv.mpf(a)-t0))), hi((t0*s*s-s)*(u-t0))])-L((1-iv.mpf(a))*s)-h0)
        else: x = iv.mpf(c0); v = lo(hh(x)-h0+h1(u)*(u-x))
        if v > -eps: worst = min(worst, v)
        else: st += [(a, c0), (c0, d)]
    Phi = base+iv.mpf(min(worst, mp.mpf(0)))/2; return Phi, base, worst, n
def direct(E, p, rat=10**8):
    """선형화 값의 독립 대조(비엄밀): 정의 (CS) 의 수치 적분과, mu 를 직접 푼 m_E. base 의 닫힌 식을 쓰지 않는다."""
    b, q, t0, q1, m = [mp.mpf(round(x*rat))/rat for x in p]; E = mp.mpf(E.numerator)/E.denominator; co = {k: mp.mpf(c.numerator)/c.denominator for k, c in CO.items()}; xi = lambda t: sum(c*t**k for k, c in co.items()); d1 = lambda t: mp.diff(xi, t); A, B = d1(mp.mpf(1)), mp.diff(xi, 1, 2)
    def P(f, v, t):   # x = v on [0,t), 1 on [t,1]
        X = lambda s: mp.quad(lambda r: v if r < t else 1, [s, t, 1] if s < t else [s, 1]); return (b*b*(v*mp.quad(lambda s: mp.diff(f, s), [0, t])+mp.quad(lambda s: mp.diff(f, s), [t, 1]))+mp.quad(lambda s: 1/X(s), [0, t])+mp.log(1-t))/2
    M = mp.matrix([[sum(co.values()), A], [A, A+B]])**-1; mu = mp.findroot(lambda u: u/(2*B)-(M[1, 0]*E+M[1, 1]*u), E*A); be, de = M[0, 0]*E+M[0, 1]*mu, M[1, 0]*E+M[1, 1]*mu
    return mp.log(1-q*q)/2+b*(be*xi(q)+de*q*d1(q))+P(lambda s: xi(q*q+(1-q*q)*s)-d1(q)**2/A*(1-q*q)*s, 0, t0)-P(xi, m, q1)
def scalars(E):   # E < E_b 와 Sigma(E) > 0
    c = {k: I(v) for k, v in CO.items()}; A, B, x0 = sum(k*v for k, v in c.items()), sum(k*(k-1)*v for k, v in c.items()), sum(c.values()); be = I(E)/(x0+A*A/(B-A)); de = be*A/(B-A); return hi(de*de*B) < 1, lo(iv.log(B/A)-be*I(E)) > 0
if __name__ == '__main__':
    t = time.time(); E = Fr(sys.argv[1]); p, viol, v = optimum(float(E)); print('E', E, '(b,q,t0,q1,m) =', np.round(p, 8), '수치 Phi %.3e, 위반 %.1e, %.0fs' % (v, viol, time.time()-t), flush=True)
    P, base, w, n = certify(E, p); dv = float(abs(direct(E, p)-mp.mpf(base.mid))); sc = scalars(E); print('E < E_b, Sigma > 0:', sc, '| 정의의 수치 적분과의 차 %.1e' % dv); good = lo(P) > 0 and all(sc) and dv < 1e-15; print('t0 근방 폭 %s, h\'\' >= %s |' % (mp.nstr(certify.dl, 3), mp.nstr(certify.c, 3)), '인증: Phi >= %s (선형화 값 %s, inf 2a >= %s, 조각 %d) %s, %.0fs' % (mp.nstr(lo(P), 6), mp.nstr(lo(base), 6), mp.nstr(w, 4), n, '양수: 통과' if good else '실패', time.time()-t))
