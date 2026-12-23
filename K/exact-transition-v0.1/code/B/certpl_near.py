# modelB/mk.py 가 ../certpl_near.py 에서 만든 사본. 직접 고치지 말 것
"""봉우리 근방 N = {z = m(E)+y, |y_i| <= a} 에서 R_pl <= G*(E). certpl_peak.py 의 상수(q0 = q*(E))를 쓴다.
승수 th(y) = th*(E) + B y (B 는 고정 부동소수 행렬), th* = (lam*, s*), s* = nu + psi e, psi = Delta_21/w. 자료 쪽 최적화는 정확한 사영(w 를 쓰지 않음).
U(y) = .5 log(1-|z|^2) - .5 log(V/A) + base - sum a_k y_k - mu s.v + E[L|D] + .5 Var(L|D) >= R_pl 이고, th* 가 정확한 최적 승수라 U(0) = R_pl(m) = G*(E), dU(0) = dR_pl(m) = (dG*/dq0) u = 0.
따라서 N 전체에서 U 의 y-헤시안이 음의 정부호이면 (N 은 0 에 대해 별모양) R_pl <= U <= G*(E).
사용: certpl_near.py E0분자 분모 d분자 분모 a[,a2,...] 등분수"""
import sys, time, itertools, numpy as np, mpmath as mp
import certpl_E as T, certpl_const as C, certpl_peak as PK
from certpl_E import TM, iv, Q, Jet, mid, lo, hi, rg
ks = (2, 3, C.K3)
def cut(v, n):   # TM 의 차수를 n 으로 줄임 (나머지는 구간으로)
    v = TM.up(v) if not isinstance(v, TM) else v; D = TM.D; R = v.R
    for i in range(n+1, len(v.c)): R = R+v.c[i]*D**i
    o = TM([]); o.c = v.c[:n+1]; o.R = R; return o
def setup_(e0, d, n=2):
    o = PK.peak(e0, d); X = o['X9']; a, b, dd = 1-X[7], X[2]-X[4], X[3]-X[5]; w = a.sqrt(); o['psi'] = b/w; o['w'] = w; al = lambda x: 0 if isinstance(x, int) else x
    S = dict(A=iv.mpf(o['A']), c={k: iv.mpf(o['c'][k]) for k in ks})
    base = sum(o['y'][k]*o['y'][k]/(2*o['c'][k]) for k in ks); u = (iv.mpf(1), 0, 0, 0); c, l = o['c'], o['l']
    # 백색 자료 j 의 F_k 성분: [(차수 k, 꼴 t, 축 i, 계수)]
    W = []
    for k in ks:
        rows, Ti = o['white'][k]
        for j in range(len(rows)): W.append([(k, 'abg'.index(ty), ax, Ti[j][i]) for i, (ty, ax) in enumerate(rows) if i <= j])
    for t in o['Te']:
        r = []
        for k in ks: r += [(k, 0, 3, t[0]*(c[k]*k)), (k, 1, 3, (t[1]*l[k]+t[2])*(c[k]*k)), (k, 2, 3, t[1]*(c[k]*k*(k-1)))]
        W.append(r)
    Mn = [(k, t, i, o['mean'][k][t][i]) for k in ks for t in range(3) for i in range(3)]
    zero = lambda x: isinstance(x, int) and x == 0
    T.N = n; ct = lambda v: cut(v, n)
    S.update(W=[[(k, t, i, ct(v)) for k, t, i, v in r if not zero(v)] for r in W], M=[(k, t, i, ct(v)) for k, t, i, v in Mn if not zero(v)], m=[ct(al(v)) for v in o['m'][:3]], nu=[ct(al(v)) for v in o['nu'][:3]], l=[ct(l[k]) for k in ks], y=[ct(o['y'][k]) for k in ks], mu=ct(o['mu']), base=ct(base), psi=ct(o['psi'])); return S, o
DEG = 5
EX = [e for e in itertools.product(range(DEG+1), repeat=4) if sum(e) <= DEG]; IX = {e: i for i, e in enumerate(EX)}; NC = len(EX)
_p = [(i, j, IX[tuple(map(sum, zip(a, b)))]) for i, a in enumerate(EX) for j, b in enumerate(EX) if sum(a)+sum(b) <= DEG]; PI, PJ, PK_ = map(np.array, zip(*_p)); O0 = IX[0, 0, 0, 0]
u_ = 2.3e-16; up = lambda x: float(x)*(1+1e-12)+1e-300
class PM:
    """(t1..t4) in [-1,1]^4 의 테일러 모형: 배정밀 계수의 다항식(총차수 <= DEG) + [-R, R]. y_i = a t_i, e = d t4. 단항식의 크기가 1 이하라 버린 항과 반올림은 절댓값 합으로 R 에 넣는다."""
    __slots__ = ('c', 'R')
    def __init__(s, c, R=0.): s.c = c; s.R = R
    @staticmethod
    def k(v, R=0.): c = np.zeros(NC); c[O0] = v; return PM(c, R)
    def n(s): return up(np.abs(s.c).sum()*(1+1e-13))
    def __add__(s, o):
        if not isinstance(o, PM): o = PM.k(float(o))
        c = s.c+o.c; return PM(c, up(s.R+o.R+u_*np.abs(c).sum()))
    __radd__ = __add__
    def __neg__(s): return PM(-s.c, s.R)
    def __sub__(s, o): return s+(-o if isinstance(o, PM) else -float(o))
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, PM): o = float(o); c = s.c*o; return PM(c, up(abs(o)*s.R+u_*np.abs(c).sum()))
        c = np.bincount(PK_, s.c[PI]*o.c[PJ], NC); a, b = np.abs(s.c), np.abs(o.c); inn = np.dot(a[PI], b[PJ]); na, nb = s.n(), o.n()
        return PM(c, up(max(na*nb-inn, 0.)+na*nb*3e-13+na*o.R+nb*s.R+s.R*o.R))   # 버린 항 = 전체 - 남은 항, 3e-13 은 반올림(항 126 개 이하의 합, 두 합의 차)
    __rmul__ = __mul__
    def ser(s, co, rem):   # c0 = 상수항, u = x/c0-1: sum co_i u^i + rem(|u|)
        c0 = float(s.c[O0]); assert c0 > 0; u = PM(s.c.copy(), s.R); u.c[O0] = 0.; u = u*(1/c0); u.R = up(u.R+3e-16*u.n()); q = up(u.n()+u.R); assert q < .9, q
        o = PM.k(co[-1])
        for a in co[-2::-1]: o = o*u+a
        o.R = up(o.R+rem(q)+1e-15*sum(abs(a) for a in co)); return c0, o
    KT = 24
    def inv(s): c0, o = s.ser([(-1.)**i for i in range(PM.KT+1)], lambda q: q**(PM.KT+1)/(1-q)); o = o*(1/c0); o.R = up(o.R+3e-16*o.n()); return o
    def log(s): c0, o = s.ser([0.]+[(-1.)**(i+1)/i for i in range(1, PM.KT+1)], lambda q: q**(PM.KT+1)/(1-q)); l = np.log(c0); o = o+l; o.R = up(o.R+1e-14*abs(l)+1e-16); return o   # 가정: libm log 상대오차 < 1e-14
    def sqrt(s):   # |C(1/2,i)| <= 1/2
        b = [1.]
        for i in range(PM.KT): b.append(b[-1]*(.5-i)/(i+1))
        c0, o = s.ser(b, lambda q: q**(PM.KT+1)/(1-q)); o = o*np.sqrt(c0); o.R = up(o.R+3e-16*o.n()); return o
TR = [(i, j) for i in range(3) for j in range(i, 3)]
class J3:   # y 에 대한 2차 제트, 성분은 PM
    __slots__ = ('v', 'g', 'h')
    def __init__(s, v, g, h): s.v, s.g, s.h = v, g, h
    def __add__(s, o):
        if not isinstance(o, J3): return J3(s.v+o, s.g, s.h)
        return J3(s.v+o.v, [a+b for a, b in zip(s.g, o.g)], [a+b for a, b in zip(s.h, o.h)])
    __radd__ = __add__
    def __neg__(s): return s*(-1.)
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, J3): return J3(s.v*o, [a*o for a in s.g], [a*o for a in s.h])
        return J3(s.v*o.v, [s.g[i]*o.v+s.v*o.g[i] for i in range(3)], [s.h[q]*o.v+s.v*o.h[q]+s.g[i]*o.g[j]+s.g[j]*o.g[i] for q, (i, j) in enumerate(TR)])
    __rmul__ = __mul__
    def fn(s, f, d1, d2): return J3(f, [d1*a for a in s.g], [d1*s.h[q]+d2*(s.g[i]*s.g[j]) for q, (i, j) in enumerate(TR)])
Z = lambda: PM.k(0.)
def lift(v): return J3(v if isinstance(v, PM) else PM.k(float(v)), [Z() for _ in range(3)], [Z() for _ in range(6)])
def jsqrt(x): s = x.v.sqrt(); r = s.inv(); return x.fn(s, r*.5, (r*r*r)*(-.25))
def jlog(x): r = x.v.inv(); return x.fn(x.v.log(), r, -(r*r))
def pm(v):   # TM(e) 또는 iv -> PM (e = d t4)
    v = v if isinstance(v, TM) else TM.up(v); D = iv.mpf(hi(TM.D)); c = np.zeros(NC); R = max(abs(lo(v.R)), abs(hi(v.R)))
    for i, x in enumerate(v.c): x = x*D**i; f = float(mid(x)); c[IX[0, 0, 0, i]] = f; w = x-iv.mpf(f); R = R+max(abs(lo(w)), abs(hi(w)))
    return PM(c, up(float(R)*(1+1e-15)))
def topm(S):
    t = lambda r: [(k, q, i, pm(v)) for k, q, i, v in r]; S2 = dict(A=pm(S['A']), c={k: pm(S['c'][k]) for k in ks}, W=[t(r) for r in S['W']], M=t(S['M'])); S2.update({n: [pm(v) for v in S[n]] for n in ('m', 'nu', 'l', 'y')}); S2.update({n: pm(S[n]) for n in ('mu', 'base', 'psi')}); return S2
def Ujet(S, B, y):
    """|y_i| <= a (= y) 위에서 U 의 y 에 대한 2차 제트 (성분은 PM)."""
    Y = []
    for i in range(3): x = lift(0.); x.v.c[IX[tuple(int(q == i) for q in range(4))]] = y; x.g[i] = PM.k(1.); Y.append(x)
    v = [Y[i]+S['m'][i] for i in range(3)]; r = 1-v[0]*v[0]-v[1]*v[1]-v[2]*v[2]; v.append(jsqrt(r))
    aff = lambda c, row: sum((Y[i]*float(row[i]) for i in range(3)), lift(c)); a = {k: aff(S['l'][i], B[i]) for i, k in enumerate(ks)}; s = [aff(c, B[3+i]) for i, c in enumerate(S['nu']+[S['psi']])]
    dt = lambda p, x: x[0]*p[0]+x[1]*p[1]+x[2]*p[2]; U_, Mx, Nx = v[0], dt(S['m'], v), dt(S['nu'], v); Us, Ms, Ns = s[0], dt(S['m'], s), dt(S['nu'], s); pw = {}
    one = lift(1.)
    def p(x, nm, n):
        if n == 0: return one
        if (nm, n) not in pw: pw[nm, n] = x if n == 1 else p(x, nm, n//2)*p(x, nm, n-n//2)
        return pw[nm, n]
    P = {}
    for k in ks:   # 꼴 t 의 기저 p(v) 와 그 s 방향 미분: Cov(L, 관측) = a_k p x_i + p' x_i + p s_i
        f = [p(U_, 'u', k-1), p(Mx, 'm', k-1), p(Mx, 'm', k-2)*Nx]; g = [p(U_, 'u', k-2)*Us*(k-1), p(Mx, 'm', k-2)*Ms*(k-1), p(Mx, 'm', k-2)*Ns+((p(Mx, 'm', k-3)*Nx*Ms*(k-2)) if k > 2 else lift(0.))]
        for t in range(3):
            c0 = a[k]*f[t]+g[t]
            for i in range(4): P[k, t, i] = c0*v[i]+f[t]*s[i]
    comb = lambda r: sum((P[k, t, i]*c for k, t, i, c in r[1:]), P[r[0][0], r[0][1], r[0][2]]*r[0][3])
    sv = s[0]*v[0]+s[1]*v[1]+s[2]*v[2]+s[3]*v[3]; s2 = s[0]*s[0]+s[1]*s[1]+s[2]*s[2]+s[3]*s[3]; var = lift(0.)
    for k in ks: var = var+(a[k]*a[k]+a[k]*sv*(2*k)+sv*sv*(k*(k-1))+s2*k)*S['c'][k]
    for r_ in S['W']: h = comb(r_); var = var-h*h
    V = lift(S['A'])
    for r_ in S['W'][-3:]:
        g = {}; h = lift(0.)
        for k, t, i, c in r_: h = h+[p(U_, 'u', k-1), p(Mx, 'm', k-1), p(Mx, 'm', k-2)*Nx][t]*c
        V = V-h*h
    o = jlog(r)*.5-jlog(V*S['A'].inv())*.5+lift(S['base'])-sv*S['mu']+comb(S['M'])+var*.5
    for i, k in enumerate(ks): o = o-a[k]*S['y'][i]
    return o
def slope(S):
    """th*(m+y) 의 기울기 (부동소수): certpl_bb.duals 의 해를 게이지 a_2 = lam_2 로 옮겨 차분."""
    import certpl_bb as bb
    f = lambda v: float(mid(v.c[0])) if isinstance(v, TM) else float(mid(iv.mpf(v))); Tm = np.zeros((len(S['W']), 3, 3, 4)); Mm = np.zeros((3, 3, 4)); m = np.array([f(v) for v in S['m']]+[0.]); nu = np.array([f(v) for v in S['nu']]+[0.])
    for j, r in enumerate(S['W']):
        for k, t, i, c in r: Tm[j, ks.index(k), t, i] += f(c)
    for k, t, i, c in S['M']: Mm[ks.index(k), t, i] += f(c)
    F = (Tm, Mm, m, nu, np.array([f(S['c'][k]) for k in ks]), np.array([f(v) for v in S['y']]), f(S['mu'])); l2 = f(S['l'][0])
    def th(y):
        z = m[:3]+y; a, _ = bb.duals(z, *F); a = a.copy(); v = np.r_[z, np.sqrt(1-z@z)]; e = (l2-a[0])/2; a[:3] += e*np.array(ks); a[3:] -= e*v; return a
    h = 1e-4; B = np.array([(th(h*e)-th(-h*e))/(2*h) for e in np.eye(3)]).T; t0 = np.r_[[f(v) for v in S['l']], [f(v) for v in S['nu']], f(S['psi'])]; return B, abs(th(np.zeros(3))-t0).max()
MA = np.array(EX)
def certify(J, a, n, ne=2):
    """t-상자 [-1,1]^4 를 n^3 x ne 로 나눠 헤시안의 범위를 구간 평가. 각 조각에서 lam_max(가운데)+|폭 행렬|_inf < 0."""
    g = lambda m: (np.linspace(-1, 1, m+1)[:-1], np.linspace(-1, 1, m+1)[1:]); (l, h), (le, he) = g(n), g(ne); I = np.array(list(itertools.product(range(n), range(n), range(n), range(ne)))); L = np.c_[l[I[:, :3]], le[I[:, 3]]]; Hh = np.c_[h[I[:, :3]], he[I[:, 3]]]
    P = []   # 변수별 거듭제곱의 구간
    for v in range(4):
        q = [(np.ones(len(I)), np.ones(len(I)))]
        for p in range(1, DEG+1): x, y = L[:, v]**p, Hh[:, v]**p; lo_, hi_ = np.minimum(x, y), np.maximum(x, y); lo_ = np.where((p % 2 == 0) & (L[:, v] < 0) & (Hh[:, v] > 0), 0., lo_); q.append((lo_, hi_))
        P.append(q)
    mn = np.zeros((NC, len(I))); mx = np.zeros((NC, len(I)))
    for i, e in enumerate(EX):
        a0, b0 = P[0][e[0]]
        for v in range(1, 4): c0, d0 = P[v][e[v]]; q = np.stack([a0*c0, a0*d0, b0*c0, b0*d0]); a0, b0 = q.min(0), q.max(0)
        mn[i], mx[i] = a0, b0
    C_ = np.zeros((len(I), 3, 3)); W = C_.copy()
    for q, (i, j) in enumerate(TR): x = J.h[q]; pc = .5*(mn+mx); pr = .5*(mx-mn); C_[:, i, j] = C_[:, j, i] = x.c@pc; W[:, i, j] = W[:, j, i] = np.abs(x.c)@pr+x.R+1e-13*np.abs(x.c).sum()
    ev = np.linalg.eigvalsh(C_)[:, -1]+W.sum(2).max(1)+1e-12*(1+np.abs(C_).max()); return ev.max(), len(I), W.max()
if __name__ == '__main__':
    e0, d = [list(map(int, sys.argv[i:i+2])) for i in (1, 3)]; t0 = time.time(); S, o = setup_(e0, d); B, gap = slope(S); S2 = topm(S)
    for a in map(float, sys.argv[5].split(',')):
        J = Ujet(S2, B, a); f = lambda x: '%.4e (e 1차 %.1e) +- %.0e' % (x.c[O0], x.c[IX[0, 0, 0, 1]], x.R); x0 = J.h; H0 = np.zeros((3, 3))
        for q, (i, j) in enumerate(TR): H0[i, j] = H0[j, i] = x0[q].c[O0]
        g0 = [max(abs(x.c[IX[0, 0, 0, i]]) for i in range(DEG+1)) for x in J.g]; w, n, rad = certify(J, a, int(sys.argv[6]))
        cons = gap < 1e-9 and abs(J.v.c[O0]-float(mid(o['info']['Gs'].c[0]))) < 1e-9 and max(g0) < 1e-7   # 정리가 말하는 U(0) = G*, dU(0) = 0 의 대조 (식이 틀리면 헤시안만으로는 드러나지 않음)
        print('a %.4f: 승수 차 %.0e | U(0) %s, G* 가운데 %.4e | 기울기(y=0) %.0e, 나머지 %.0e | 헤시안 고유값 %s 나머지 %.1e | 최대 고유값 상계 %.5f (조각 %d, 폭 %.1e) %s | %.0fs' % (a, gap, f(J.v), float(mid(o['info']['Gs'].c[0])), max(g0), max(x.R for x in J.g), np.linalg.eigvalsh(H0), max(x.R for x in J.h), w, n, rad, '통과' if w < 0 and cons else '실패', time.time()-t0), flush=True)
