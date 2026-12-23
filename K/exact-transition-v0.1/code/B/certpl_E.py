# modelB/mk.py 가 ../certpl_E.py 에서 만든 사본. 직접 고치지 말 것
"""에너지 구간 [E0-d, E0+d] 에서의 상수: 테일러 모형 (e = E - E0 의 N=5차 다항식 + 구간 나머지). certpl_const.py 의 식을 그대로 쓴다.
 X*(E) 는 5차 다항식 p(e) + r 로 놓고 크라프치크로 |r| 를 가둔다(존재, 비퇴화, 유일성이 구간의 모든 E 에서). (H1), (H2), (H3) 도 구간 전체에서 확인.
출력 배열: 상수마다 [c0, ..., c5, rho], 참값 = sum c_i e^i + rho(e), rho 는 구간.  사용: certpl_E.py E0분자 분모 d분자 분모 q0분자 분모 출력.npz"""
import sys, time, numpy as np, mpmath as mp
import certpl_const as C
from certpl_const import iv, Q, Jet, mid, lo, hi, model
N = 5
class TM:
    D = None   # 구간 [-d, d]
    def __init__(s, c, R=None): s.c = list(c)+[iv.mpf(0)]*(N+1-len(c)); s.R = iv.mpf(0) if R is None else R
    @staticmethod
    def up(o): return o if isinstance(o, TM) else TM([iv.mpf(o)])
    def rng(s):
        x = s.c[N]
        for a in s.c[N-1::-1]: x = x*TM.D+a
        return x+s.R
    def __add__(s, o):
        if isinstance(o, Jet): return NotImplemented
        o = TM.up(o); return TM([a+b for a, b in zip(s.c, o.c)], s.R+o.R)
    __radd__ = __add__
    def __neg__(s): return TM([-a for a in s.c], -s.R)
    def __sub__(s, o):
        if isinstance(o, Jet): return NotImplemented
        return s+(-TM.up(o))
    def __rsub__(s, o): return TM.up(o)-s
    def __mul__(s, o):
        if isinstance(o, Jet): return NotImplemented
        if not isinstance(o, TM): o = iv.mpf(o); return TM([a*o for a in s.c], s.R*o)
        c = [iv.mpf(0)]*(2*N+1)
        for i in range(N+1):
            for j in range(N+1): c[i+j] += s.c[i]*o.c[j]
        x = iv.mpf(0)
        for a in c[:N:-1]: x = x*TM.D+a
        P = lambda t: TM(t.c).rng(); return TM(c[:N+1], x*TM.D**(N+1)+P(s)*o.R+P(o)*s.R+s.R*o.R)
    __rmul__ = __mul__
    def __abs__(s): return abs(s.rng())
    def split(s): u = TM([iv.mpf(0)]+s.c[1:], s.R)*(1/s.c[0]); return s.c[0], u, 1+u.rng()
    def ser(s, a, rem):   # sum_{i<=N} a_i u^i + rem(1+u 의 범위) u^{N+1}
        c0, u, r = s.split(); assert lo(r) > 0; o = TM.up(a[N])
        for i in range(N-1, -1, -1): o = o*u+a[i]
        return o+TM([], u.rng()**(N+1)*rem(r))
    def inv(s): return s.ser([(-1)**i for i in range(N+1)], lambda r: (-1)**(N+1)/r)*(1/s.c[0])
    def sqrt(s):   # 이항계수 b_i = C(1/2,i), 라그랑주 나머지 b_{N+1} xi^{1/2-(N+1)}
        b = [iv.mpf(1)]
        for i in range(N+1): b.append(b[-1]*(Q(1, 2)-i)/(i+1))
        return s.ser(b[:N+1], lambda r: b[N+1]*iv.sqrt(hull(1, r))/hull(1, r)**(N+1))*iv.sqrt(s.c[0])
    def log(s): return s.ser([0]+[Q((-1)**(i+1), i) for i in range(1, N+1)], lambda r: Q((-1)**N, N+1)/hull(1, r)**(N+1))+iv.log(s.c[0])
    def __truediv__(s, o):
        if isinstance(o, TM): return s*o.inv()
        return s*(1/iv.mpf(o))
    def __rtruediv__(s, o): return s.inv()*o
    def __pow__(s, k):
        o = TM.up(1)
        for _ in range(k): o = o*s
        return o
def hull(a, r): return iv.mpf([min(mp.mpf(a), lo(r)), max(mp.mpf(a), hi(r))])
T_ = type(iv.mpf(1))
for nm in ('__mul__', '__add__', '__sub__', '__truediv__'):
    old = getattr(T_, nm); setattr(T_, nm, (lambda old: lambda s, o: NotImplemented if isinstance(o, (Jet, TM)) else old(s, o))(old))
_lift = Jet.lift
Jet.lift = lambda s, o: Jet(o, [iv.mpf(0)]*len(s.g), [[iv.mpf(0)]*len(s.g) for _ in s.g]) if isinstance(o, TM) else _lift(s, o)
class IV:   # certpl_const 안에서 쓰는 iv 의 대리: sqrt, log 만 TM 을 받는다
    mpf = staticmethod(lambda x: x if isinstance(x, TM) else iv.mpf(x)); sqrt = staticmethod(lambda x: x.sqrt() if isinstance(x, TM) else iv.sqrt(x)); log = staticmethod(lambda x: x.log() if isinstance(x, TM) else iv.log(x))
rg = lambda x: x.rng() if isinstance(x, TM) else iv.mpf(x)
def setup():   # 식은 certpl_const 의 것을 쓰고 수 체계만 바꾼다
    C.iv = IV; C.lo = lambda x: lo(rg(x)); C.hi = lambda x: hi(rg(x)); C.mid = lambda x: mid(x.c[0] if isinstance(x, TM) else x)
def path(E0, q, lam2, x0):   # x(e) 의 N차 다항식 (비엄밀, 고정밀 보간)
    h = mp.mpf(10)**-6; P = []; nodes = range(-3, 4)
    for n in nodes:
        M = model(E0+iv.mpf(n*h)); f = lambda x: C.G([Jet.var(x[i], i, 8) for i in range(8)], lam2, q, M); x, H = C.solve_mp(f, list(x0)); P.append(x)
        if n == 0: H0 = H
    Vi = mp.matrix([[mp.mpf(n)**i for i in range(7)] for n in nodes])**-1; return [[sum(Vi[i, m]*P[m][a] for m in range(7))/h**i for i in range(N+1)] for a in range(8)], H0
def krawE(p, H, E0, q, lam2):
    Y = H**-1; M = model(TM([E0, iv.mpf(1)])); X0 = [TM([iv.mpf(a) for a in c]) for c in p]; f0 = [g.rng() for g in C.G([Jet.var(x, i, 8) for i, x in enumerate(X0)], lam2, q, M).g]
    r = [2*max(abs(lo(s)), abs(hi(s)))+mp.mpf(10)**-40 for s in (sum(iv.mpf(Y[i, j])*f0[j] for j in range(8)) for i in range(8))]
    for it in range(12):
        R = [iv.mpf([-a, a]) for a in r]; X = [TM(x.c, x.R+b) for x, b in zip(X0, R)]; J = C.G([Jet.var(x, i, 8) for i, x in enumerate(X)], lam2, q, M); ok = True; nrm = 0; nr = []
        for i in range(8):
            row = [(iv.mpf(int(i == k))-sum((J.h[j][k]*iv.mpf(Y[i, j]) for j in range(8)), iv.mpf(0))) for k in range(8)]; row = [rg(a) for a in row]
            K = -sum(iv.mpf(Y[i, j])*f0[j] for j in range(8))+sum(row[k]*R[k] for k in range(8)); m = max(abs(lo(K)), abs(hi(K))); nr.append(m); ok &= m < r[i]; nrm = max(nrm, sum(max(abs(lo(a)), abs(hi(a))) for a in row)*1)
        if ok: return X, nrm, max(r)
        r = [max(a, b)*mp.mpf('1.5') for a, b in zip(r, nr)]
    return None, nrm, max(r)
def constantsE(e0, d, q0, verbose=False):
    """e0, d, q0: (분자, 분모). certpl_const.constants 를 수 체계만 바꿔 실행."""
    TM.D = Q(*d)*iv.mpf([-1, 1]); E0 = Q(*e0); q = Q(*q0); t = C.start(e0[0]/e0[1], q0[0]/q0[1]); lam2 = iv.mpf(float(t[0]))
    p, H = path(E0, q, lam2, [mp.mpf(float(a)) for a in t[1:]]); setup(); X, nrm, rr = krawE(p, H, E0, q, lam2); assert X is not None, ('크라프치크 실패', float(nrm))
    keep = C.start, C.krawczyk, C.solve_mp, C.Q
    C.start = lambda *a: t; C.solve_mp = lambda f, x, n=30: (None, None); C.krawczyk = lambda f, x, H: (True, X, nrm); C.G, G_ = (lambda x, *a: G_(x, *a)), C.G
    first = [True]
    def Q2(a, b=1):
        if first[0]: first[0] = False; return TM([E0, iv.mpf(1)])
        return Q(a, b)
    C.Q = Q2
    try: o = C.constants(e0[0], e0[1], q0[0], q0[1])
    finally: C.start, C.krawczyk, C.solve_mp, C.Q = keep
    o['info'].update(kraw=nrm, rr=rr); return o
def fl4(v): v = TM.up(v); return [C_fl(x) for x in v.c]+[C_fl(v.R)]   # (N+2,2): c0..cN, rho
def C_fl(v): v = iv.mpf(v); a, b = float(lo(v)), float(hi(v)); return (np.nextafter(a, -np.inf) if a else 0., np.nextafter(b, np.inf) if b else 0.)
def packE(o, e0, d, q0):
    ks = [2, 3, C.K3]; c, l = o['c'], o['l']; n = 25; T = np.zeros((n, 3, 3, 4, N+2, 2)); M = np.zeros((3, 3, 4, N+2, 2)); jj = 0
    for a, k in enumerate(ks):
        rows, Ti = o['white'][k]
        for j in range(len(rows)):
            for i, (ty, ax) in enumerate(rows):
                if i <= j: T[jj, a, 'abg'.index(ty), ax] = fl4(Ti[j][i])
            jj += 1
        for t in range(3):
            for i in range(3): M[a, t, i] = fl4(o['mean'][k][t][i])
    for j in range(3):
        t = o['Te'][j]
        for a, k in enumerate(ks): T[jj, a, 0, 3] = fl4(t[0]*(c[k]*k)); T[jj, a, 1, 3] = fl4((t[1]*l[k]+t[2])*(c[k]*k)); T[jj, a, 2, 3] = fl4(t[1]*(c[k]*k*(k-1)))
        jj += 1
    vec = lambda v: np.array([fl4(x) if not isinstance(x, int) else np.zeros((N+2, 2)) for x in v]); base = sum(o['y'][k]*o['y'][k]/(2*c[k]) for k in ks)
    return dict(T=T, M=M, m=vec(o['m']), nu=vec(o['nu']), c=np.array([C_fl(c[k]) for k in ks]), y=vec([o['y'][k] for k in ks]), mu=np.array(fl4(o['mu'])), A=np.array(C_fl(o['A'])), base=np.array(fl4(base)), logA=np.array(C_fl(iv.log(o['A']))), d=C_fl(hi(Q(*d)))[1], E=e0[0]/e0[1], q0=q0[0]/q0[1], x=np.r_[o['lam2'], [float(mid(v.c[0])) for v in (o['X'] if 'X' in o else [])]], info=np.array(o['line']))
def make(e0, d, q0, out):
    o = constantsE(e0, d, q0); i = o['info']; f = lambda v: '[%s, %s]' % (mp.nstr(lo(rg(v)), 6), mp.nstr(hi(rg(v)), 6)); o['line'] = 'E0 %d/%d d %d/%d q0 %d/%d: 크라프치크 |I-YH| <= %s, 나머지 %s | s <= %s | det Delta %s det C %s (H3) det %s' % (*e0, *d, *q0, mp.nstr(i['kraw'], 3), mp.nstr(i['rr'], 3), mp.nstr(i['s'], 6), f(i['detDelta']), f(i['detC']), f(i['H3'])); np.savez(out, **packE(o, e0, d, q0)); return o['line']
if __name__ == '__main__': t0 = time.time(); a = list(map(int, sys.argv[1:7])); print(make(a[:2], a[2:4], a[4:6], sys.argv[7]), '%.0fs' % (time.time()-t0))
