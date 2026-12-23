# modelB/mk.py 가 ../certpl_const.py 에서 만든 사본. 직접 고치지 말 것
"""심은 고정점의 구간 인증, 1부: 상수. 모형 A = 3/5, 9/25, 1/25 (차수 2,3,8), E 와 q0 는 유리수.
 (1) 크라프치크로 G 의 정류점 X*(q0) 의 존재와 (게이지 lam_2 고정 후) 비퇴화: (H1), (H6).  (2) C* > 0, det Delta < 0, s < 1: (H1), (H2).
 (3) u 성분을 뺀 4x4 슈어 여인수의 행렬식 != 0: (H3).  (4) 심은 자료 D 의 백색화 행렬 T: 인증 2부(certpl_bb.py)의 입력.
모두 mpmath.iv (dps 50). 사용: certpl_const.py E분자 E분모 q0분자 q0분모 출력.npz"""
import sys, itertools, time, numpy as np, mpmath as mp
from mpmath import iv
from math import factorial, prod
mp.mp.dps = 50; iv.dps = 50
Q = lambda a, b=1: iv.mpf(int(a))/int(b)
from mdl import CO, K3
mid = lambda x: mp.mpf(x.mid) if hasattr(x, 'mid') else mp.mpf(x)
lo = lambda x: mp.mpf(x.a); hi = lambda x: mp.mpf(x.b)
class Jet:   # 2차까지의 전방 미분 (계수는 iv)
    def __init__(s, v, g, h): s.v, s.g, s.h = v, g, h
    @staticmethod
    def var(v, i, n): return Jet(v, [iv.mpf(int(j == i)) for j in range(n)], [[iv.mpf(0)]*n for _ in range(n)])
    def lift(s, o): n = len(s.g); return o if isinstance(o, Jet) else Jet(iv.mpf(o), [iv.mpf(0)]*n, [[iv.mpf(0)]*n for _ in range(n)])
    def __add__(s, o): o = s.lift(o); n = len(s.g); return Jet(s.v+o.v, [a+b for a, b in zip(s.g, o.g)], [[s.h[i][j]+o.h[i][j] for j in range(n)] for i in range(n)])
    __radd__ = __add__
    def __neg__(s): return s*(-1)
    def __sub__(s, o): return s+(-s.lift(o))
    def __rsub__(s, o): return s.lift(o)-s
    def __mul__(s, o):
        n = len(s.g)
        if not isinstance(o, Jet): return Jet(s.v*o, [a*o for a in s.g], [[a*o for a in r] for r in s.h])
        return Jet(s.v*o.v, [s.g[i]*o.v+s.v*o.g[i] for i in range(n)], [[s.h[i][j]*o.v+s.v*o.h[i][j]+s.g[i]*o.g[j]+s.g[j]*o.g[i] for j in range(n)] for i in range(n)])
    __rmul__ = __mul__
    def fn(s, f, d1, d2): n = len(s.g); return Jet(f, [d1*a for a in s.g], [[d1*s.h[i][j]+d2*s.g[i]*s.g[j] for j in range(n)] for i in range(n)])
    def inv(s): r = 1/s.v; return s.fn(r, -r*r, 2*r*r*r)
    def log(s): r = 1/s.v; return s.fn(iv.log(s.v), r, -r*r)
    def __pow__(s, k):
        if k == 0: return s.lift(1)
        return s.fn(s.v**k, k*s.v**(k-1), (k*(k-1)*s.v**(k-2) if k > 1 else iv.mpf(0)))
def model(E):
    c = {k: Q(*v) for k, v in CO.items()}; A = sum(k*c[k] for k in c); B = sum(k*(k-1)*c[k] for k in c); b = E/(sum(c.values())+A*A/(B-A)); d = b*A/(B-A); y = {k: c[k]*(b+k*d) for k in c}; return c, A, y, sum(k*y[k] for k in c)
def G(x, lam2, q, M):   # x = (lam3, lam8, rho0, sig0, rho, sig, tau, r) : Jet 또는 iv
    c, A, y, mu = M; l3, l8, r0, s0, rh, sg, ta, r = x; l = {2: lam2, 3: l3, K3: l8}
    K0 = lambda X, p, z: sum(((l[k]*l[k])*X**k+2*k*(l[k]*X**(k-1)*p)+k*(k-1)*(X**(k-2)*p*p)+k*(X**(k-1)*z))*c[k] for k in c)
    al = sum((l[k]*(k*q**(k-1))+ta*(k*(k-1)*q**(k-2)))*c[k] for k in c); be = sum(c[k]*k*q**(k-1) for k in c)
    a, b, d = 1-r, r0-rh, s0-sg; det = a*d-b*b; C0, C1, C2 = r-q*q, rh-ta*q, sg-ta*ta
    one = r*0+1; dK = K0(one, r0, s0)-K0(r, rh, sg)-(al*al*a+2*(al*b*be)+d*(be*be))*(1/A)
    lg = (det*(-A)).log() if isinstance(det, Jet) else iv.log(-A*det); di = det.inv() if isinstance(det, Jet) else 1/det
    out = lg*Q(1, 2)+(d*C0-2*(b*C1)+a*C2)*di*Q(1, 2)+dK*Q(1, 2)-r0*mu
    for k in c: out = out+(l[k]*(q**k-1)+ta*(k*q**(k-1)))*y[k]
    return out
def _patch():   # iv.mpf (연산) Jet 이 Jet 쪽 연산으로 넘어가게 한다
    T = type(iv.mpf(1))
    for nm in ('__mul__', '__add__', '__sub__'):
        old = getattr(T, nm); setattr(T, nm, (lambda old: lambda s, o: NotImplemented if isinstance(o, Jet) else old(s, o))(old))
_patch()
def solve_mp(f, x, n=30):
    for _ in range(n):
        J = f([iv.mpf(a) for a in x]); H = mp.matrix(8, 8); g = mp.matrix(8, 1)
        for i in range(8):
            g[i] = mid(J.g[i])
            for j in range(8): H[i, j] = mid(J.h[i][j])
        d = mp.lu_solve(H, -g); x = [a+b for a, b in zip(x, d)]
        if max(abs(t) for t in d) < mp.mpf(10)**-44: break
    return x, H
def krawczyk(f, x, H, rad=mp.mpf(10)**-36):
    Y = H**-1; f0 = f([iv.mpf(a) for a in x]).g; X = [iv.mpf([a-rad, a+rad]) for a in x]; J = f(X); ok = True; nrm = mp.mpf(0); new = []
    for i in range(8):
        s = sum(iv.mpf(Y[i, j])*f0[j] for j in range(8)); row = [iv.mpf(int(i == k))-sum(iv.mpf(Y[i, j])*J.h[j][k] for j in range(8)) for k in range(8)]; nrm = max(nrm, sum(max(abs(lo(a)), abs(hi(a))) for a in row)); K = iv.mpf(x[i])-s+sum(row[k]*(X[k]-x[k]) for k in range(8)); new.append(K); ok &= lo(K) > lo(X[i]) and hi(K) < hi(X[i])
    return ok and nrm < 1, new, nrm
# ---- 4차원 틀 (u, f1, f2, e) 의 특징 벡터 (iv). 특징 = 정규화한 단항식, 차수별
FE = {k: [a for a in itertools.product(range(k+1), repeat=4) if sum(a) == k] for k in CO}
def feat(c, k, x, dirs=()):
    """F_k 의 dirs 방향 도함수의 x 에서의 특징 벡터 (dict 단항식 -> iv)."""
    out = {}
    for a in FE[k]:
        terms = [(iv.mpf(1), a)]
        for D in dirs:
            nt = []
            for co, b in terms:
                for j in range(4):
                    if b[j] and not (isinstance(D[j], int) and D[j] == 0): nt.append((co*D[j]*b[j], b[:j]+(b[j]-1,)+b[j+1:]))
            terms = nt
        s = iv.mpf(0); zero = True
        for co, b in terms:
            if any(b[j] and isinstance(x[j], int) and x[j] == 0 for j in range(4)): continue
            t = co
            for j in range(4):
                if b[j]: t = t*x[j]**b[j]
            s += t; zero = False
        if not zero: out[a] = s*iv.sqrt(c[k]*Q(factorial(k), prod(factorial(i) for i in a)))
    return out
def dot(f, g): return sum((f[a]*g[a] for a in f if a in g), iv.mpf(0))
def lin(cs):
    out = {}
    for w, f in cs:
        for a in f: out[a] = out.get(a, iv.mpf(0))+w*f[a]
    return out
def chol(Gm):   # 구간 촐레스키, 성공하면 양의 정부호
    n = len(Gm); L = [[iv.mpf(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            s = Gm[i][j]-sum((L[i][k]*L[j][k] for k in range(j)), iv.mpf(0))
            if i == j:
                assert lo(s) > 0, '양의 정부호 실패'; L[i][i] = iv.sqrt(s)
            else: L[i][j] = s/L[j][j]
    return L
def linv(L):
    n = len(L); X = [[iv.mpf(0)]*n for _ in range(n)]
    for j in range(n):
        X[j][j] = 1/L[j][j]
        for i in range(j+1, n): X[i][j] = -sum((L[i][k]*X[k][j] for k in range(j, i)), iv.mpf(0))/L[i][i]
    return X
def start(E, q0):
    from exist_sim import stat; from mdl import first; co, E1, q1, t = first(); n = max(2, int(max(abs(E-E1)/2e-3, abs(q0-q1)/.02))+2)
    t0 = t
    for n in (n, n+3, 2*n+3, 4*n+5, 8*n+7):
        t = t0
        for a in np.linspace(0, 1, n)[1:]: t, res, g = stat(co, E1+(E-E1)*a, q1+(q0-q1)*a, t)
        if res < 1e-8: break
    assert res < 1e-8; return t.numpy()
def constants(En, Ed, qn, qd, verbose=True):
    E, q = Q(En, Ed), Q(qn, qd); M = c, A, y, mu = model(E); t = start(En/Ed, qn/qd); lam2 = iv.mpf(float(t[0])); n = 8
    f = lambda x: G([Jet.var(x[i], i, n) for i in range(n)], lam2, q, M); x, H = solve_mp(f, [mp.mpf(float(a)) for a in t[1:]]); ok, X, nrm = krawczyk(f, x, H); assert ok, '크라프치크 실패'
    l3, l8, r0, s0, rh, sg, ta, r = X; l = {2: lam2, 3: l3, K3: l8}; Gv = G(X, lam2, q, M); a, b, d = 1-r, r0-rh, s0-sg; det = a*d-b*b; C0, C1, C2 = r-q*q, rh-ta*q, sg-ta*ta; dC = C0*C2-C1*C1
    assert hi(det) < 0 and lo(C0) > 0 and lo(dC) > 0 and lo(q*q) > 0 and hi(r) < 1
    # (H2) T(W) = Delta K''[W] Delta, 기저 (W11, W12, W22). K''(X)[W]: IDENTITY 의 K 를 두 번 미분
    KX = lambda i, j, m: None
    def sigW(W11, W12, W22):   # K'(X) 의 W 방향 미분 (대칭 행렬 성분 11, 12, 22)
        o = [iv.mpf(0)]*3
        for k in c:
            p = lambda e: r**e if e >= 0 else iv.mpf(0)
            g11r = l[k]**2*k*(k-1)*p(k-2)+2*l[k]*k*(k-1)*(k-2)*p(k-3)*rh+k*(k-1)*(k-2)*((k-3)*p(k-4)*rh*rh+p(k-3)*sg); g11p = 2*l[k]*k*(k-1)*p(k-2)+2*k*(k-1)*(k-2)*p(k-3)*rh; g11s = k*(k-1)*p(k-2)
            g12r = l[k]*k*(k-1)*p(k-2)+k*(k-1)*(k-2)*p(k-3)*rh; g12p = k*(k-1)*p(k-2); g22r = k*(k-1)*p(k-2)
            o[0] += c[k]*(g11r*W11+g11p*W12+g11s*W22); o[1] += c[k]*(g12r*W11+g12p*W12); o[2] += c[k]*g22r*W11
        return o
    def TW(W):
        S = sigW(*W); D = [[a, b], [b, d]]; Sm = [[S[0], S[1]], [S[1], S[2]]]; R = [[sum(D[i][p]*Sm[p][s]*D[s][j] for p in (0, 1) for s in (0, 1)) for j in (0, 1)] for i in (0, 1)]; return [R[0][0], R[0][1], R[1][1]]
    cols = [TW([iv.mpf(int(i == j)) for i in range(3)]) for j in range(3)]; Tm = np.array([[float(mid(cols[j][i])) for j in range(3)] for i in range(3)]); w, V = np.linalg.eig(Tm); sfl = max(abs(w)); assert np.isreal(w).all(); Vi = np.linalg.inv(V.real)
    Vq = [[iv.mpf(float(V.real[i, j])) for j in range(3)] for i in range(3)]; Viq = [[iv.mpf(float(Vi[i, j])) for j in range(3)] for i in range(3)]
    # V^-1 T V 의 무한대 노름 / (1 - |I - Vi V|) >= rho(T)
    e = max(sum(hi(abs(iv.mpf(int(i == j))-sum(Viq[i][k]*Vq[k][j] for k in range(3)))) for j in range(3)) for i in range(3)); assert e < 1; sup = max(sum(hi(abs(sum(Viq[i][k]*cols[m][k]*Vq[m][j] for k in range(3) for m in range(3)))) for j in range(3)) for i in range(3))/(1-e); assert sup < 1
    # 틀
    L00 = iv.sqrt(C0); L10 = C1/L00; L11 = iv.sqrt(dC/C0); u = (iv.mpf(1), 0, 0, 0); m = (q, L00, 0, 0); nu = (ta, L10, L11, 0); I = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    iD = [[d/det, -b/det], [-b/det, a/det]]; iC = [[C2/dC, -C1/dC], [-C1/dC, C0/dC]]; De = [[a, b], [b, d]]; W = [[sum(De[i][k]*iC[k][j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
    x1 = (0, W[0][0]*L00+W[0][1]*L10, W[0][1]*L11, 0); x2 = (0, W[1][0]*L00+W[1][1]*L10, W[1][1]*L11, 0)
    al = sum(c[k]*(l[k]*k*q**(k-1)+k*(k-1)*q**(k-2)*ta) for k in c); be = sum(c[k]*k*q**(k-1) for k in c); p = [al*x1[i]+be*x2[i] for i in range(4)]
    # 조건부 평균 M_k(x) = (u.x)^{k-1}(aM.x) + (m.x)^{k-1}(bM.x) + (m.x)^{k-2}(nu.x)(gM.x)
    mean = {k: ([(y[k] if i == 0 else 0)-c[k]*k*p[i]/A for i in range(3)], [c[k]*k*(l[k]*x1[i]+x2[i]) for i in range(3)], [c[k]*k*(k-1)*x1[i] for i in range(3)]) for k in c}
    # span 안 자료의 백색화: 차수마다 공분산 함수 c_k * (위 세 꼴). 기저 함수의 그람 = <특징, 특징>
    white = {}
    for k in c:
        rows = [('a', i) for i in range(3)]+[('b', i) for i in range(3)]+([('g', 1), ('g', 2)] if k > 2 else [])   # k=2 는 6 개로 2차 형식 전체에 모자람: 아래에서 보충
        if k == 2: rows = [('a', 0), ('a', 1), ('a', 2), ('b', 1), ('b', 2), ('g', 2)]
        fs = []
        for ty, i in rows:
            ei = I[i]
            # 함수 (u.x)^{k-1}(x_i) <-> 관측 d_i F_k(u)/(c_k k) 등
            if ty == 'a': fs.append(lin([(1/(c[k]*k), feat(c, k, u, [ei]))]))
            elif ty == 'b': fs.append(lin([(1/(c[k]*k), feat(c, k, m, [ei]))]))
            else:   # d_nu d_i F_k(m) 의 공분산 함수 = c_k [k (k-1) (m.x)^{k-2}(nu.x) x_i]
                fs.append(lin([(1/(c[k]*k*(k-1)), feat(c, k, m, [nu, ei]))]))
        Gm = [[dot(f1, f2) for f2 in fs] for f1 in fs]; Ti = linv(chol(Gm)); white[k] = (rows, Ti)
    # e 방향: d_e F(u), g1(e), g2(e)
    FF = lambda x_, dirs, w=None: {(k, a_): v for k in c for a_, v in lin([((w[k] if w else iv.mpf(1)), feat(c, k, x_, dirs))]).items()}
    eR = lambda x_: [FF(u, [x_]), lin([(iv.mpf(1), FF(m, [x_], l)), (iv.mpf(1), FF(m, [nu, x_]))]), FF(m, [x_])]
    er = eR(I[3]); Pp = [[dot(f1, f2) for f2 in er] for f1 in er]; Te = linv(chol(Pp))
    # (H3) 4x4
    E3 = [I[0], I[1], I[2]]; T1r = lambda a_, b_: lin([(iv.mpf(1), FF(m, [a_, b_], l)), (iv.mpf(1), FF(m, [nu, a_, b_]))]); T2r = lambda a_, b_: FF(m, [a_, b_])
    # 평균장의 특징 벡터: D0 평균 + Psi 의 D0 조건부 사영
    fu = {k: feat(c, k, u) for k in c}; Mv = lin([(y[k]/c[k], {(k, a_): v for a_, v in fu[k].items()}) for k in c]+[(iv.mpf(1), lin([(iv.mpf(1), FF(m, [x1], l)), (iv.mpf(1), FF(m, [nu, x1])), (iv.mpf(1), FF(m, [x2]))]))]+[(-p[i]/A, FF(u, [I[i]])) for i in (1, 2)])
    Hs = [[iv.mpf(0)]*6 for _ in range(6)]   # F 는 nu 에 일차라 nu-nu 블록의 평균은 0
    for i in range(3):
        for j in range(3): Hs[i][j] = dot(T1r(E3[i], E3[j]), Mv); Hs[i][3+j] = Hs[3+j][i] = dot(T2r(E3[i], E3[j]), Mv); 
    rw = [T1r(E3[i], I[3]) for i in range(3)]+[T2r(E3[i], I[3]) for i in range(3)]; B = [[sum((Te[j][k]*dot(er[k], f1) for k in range(3)), iv.mpf(0)) for j in range(3)] for f1 in rw]
    Co = [[dot(rw[i], rw[j])-sum(B[i][k]*B[j][k] for k in range(3)) for j in range(6)] for i in range(6)]; W6 = [[iv.mpf(0)]*6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            W6[i][j] = a*Co[i][j]+b*(Co[i][3+j]+Co[3+i][j])+d*Co[3+i][3+j]; W6[i][3+j] = a*Co[i][3+j]+b*Co[3+i][3+j]; W6[3+j][i] = W6[i][3+j]; W6[3+i][3+j] = a*Co[3+i][3+j]
    # Phi 의 (r, rho, sig) 도함수 (S, lam 고정)
    xs = [Jet.var(v, i, 3) for i, v in enumerate((r, rh, sg))]
    def Phi(R, P, S):
        D1_, D2_, D3_ = 1-R, r0-P, s0-S; dt = D1_*D3_-D2_*D2_
        K_ = sum((R**k*(l[k]*l[k])+R**(k-1)*P*(2*k*l[k])+R**(k-2)*P*P*(k*(k-1))+R**(k-1)*S*k)*c[k] for k in c)
        kr = sum((R**(k-1)*(l[k]*l[k]*k)+R**(k-2)*P*(2*l[k]*k*(k-1))+((R**(k-3)*P*P*(k*(k-1)*(k-2))) if k > 2 else R*0)+R**(k-2)*S*(k*(k-1)))*c[k] for k in c); kp = sum((R**(k-1)*(2*k*l[k])+R**(k-2)*P*(2*k*(k-1)))*c[k] for k in c); ks = sum(R**(k-1)*(k*c[k]) for k in c)
        return (dt*(-1)).log()*Q(1, 2)-(K_+kr*D1_+kp*D2_+ks*D3_)*Q(1, 2)
    ph = Phi(*xs); g_, H_ = ph.g, ph.h; D1m = [[2*(m[i] if i < 3 else 0) for i in range(3)]+[iv.mpf(0)]*3, [nu[i] for i in range(3)]+[m[i] for i in range(3)], [iv.mpf(0)]*3+[2*nu[i] for i in range(3)]]
    Mx = [[Hs[i][j]+W6[i][j]+sum(D1m[p_][i]*H_[p_][s_]*D1m[s_][j] for p_ in range(3) for s_ in range(3)) for j in range(6)] for i in range(6)]
    for i in range(3): Mx[i][i] += 2*g_[0]; Mx[3+i][3+i] += 2*g_[2]; Mx[i][3+i] += g_[1]; Mx[3+i][i] += g_[1]
    ix = [1, 2, 4, 5]; M4 = [[Mx[i][j] for j in ix] for i in ix]
    def det_(Mm):
        if len(Mm) == 1: return Mm[0][0]
        return sum(((-1)**j*Mm[0][j]*det_([r_[:j]+r_[j+1:] for r_ in Mm[1:]]) for j in range(len(Mm))), iv.mpf(0))
    d4 = det_(M4); assert lo(d4) > 0 or hi(d4) < 0; ev = np.linalg.eigvalsh(np.array([[float(mid(M4[i][j])) for j in range(4)] for i in range(4)]))
    info = dict(G=Gv, s=sup, detDelta=det, detC=dC, C0=C0, H3=d4, H3ev=ev, r=r, kraw=nrm, width=max(hi(v)-lo(v) for v in X))
    return dict(E=E, q=q, c=c, A=A, y=y, mu=mu, l=l, m=m, nu=nu, mean=mean, white=white, Te=Te, info=info, x=[float(mid(v)) for v in X], lam2=float(t[0]))
def fl(v):   # iv -> (아래, 위) float, 한 칸 바깥
    a, b = float(lo(iv.mpf(v))), float(hi(iv.mpf(v))); return np.nextafter(a, -np.inf), np.nextafter(b, np.inf)
def pack(o):
    """2부의 배열. 백색 기저 함수 j 의 차수 k 부분: (u.x)^{k-1}(al.x)+(m.x)^{k-1}(be.x)+(m.x)^{k-2}(nu.x)(ga.x), 계수 T[j,k,3,4,2]."""
    ks = [2, 3, K3]; J = []; c, l = o['c'], o['l']
    for a, k in enumerate(ks):
        rows, Ti = o['white'][k]
        for j in range(len(rows)):
            Z = np.zeros((3, 3, 4, 2))
            for i, (ty, ax) in enumerate(rows):
                if i <= j: Z[a, 'abg'.index(ty), ax] = fl(Ti[j][i])
            J.append(Z)
    for j in range(3):   # e 방향: d_eF(u), g1(e), g2(e) 의 공분산 함수
        Z = np.zeros((3, 3, 4, 2)); t = o['Te'][j]
        for a, k in enumerate(ks): Z[a, 0, 3] = fl(t[0]*c[k]*k); Z[a, 1, 3] = fl((t[1]*l[k]+t[2])*c[k]*k); Z[a, 2, 3] = fl(t[1]*c[k]*k*(k-1))
        J.append(Z)
    Mm = np.zeros((3, 3, 4, 2))
    for a, k in enumerate(ks):
        for t in range(3):
            for i in range(3): Mm[a, t, i] = fl(o['mean'][k][t][i])
    vec = lambda v: np.array([fl(x) if not isinstance(x, int) else (0., 0.) for x in v]); base = sum(o['y'][k]**2/(2*c[k]) for k in ks)
    return dict(T=np.array(J), M=Mm, m=vec(o['m']), nu=vec(o['nu']), c=vec([c[k] for k in ks]), y=vec([o['y'][k] for k in ks]), mu=np.array(fl(o['mu'])), A=np.array(fl(o['A'])), base=np.array(fl(base)), logA=np.array(fl(iv.log(o['A']))), G=float(mid(o['info']['G'])), q0=float(mid(o['q'])), E=float(mid(o['E'])), x=np.r_[o['lam2'], o['x']])
if __name__ == '__main__':
    t0 = time.time(); a = list(map(int, sys.argv[1:5])); o = constants(*a); i = o['info']; f = lambda v: mp.nstr(mid(v), 10)
    print('E = %d/%d, q0 = %d/%d: 크라프치크 통과 (|I-YH| <= %s, 폭 %s)' % (*a, mp.nstr(i['kraw'], 3), mp.nstr(i['width'], 3)), '| G', f(i['G']), 'r*', f(i['r']), '| s <=', mp.nstr(i['s'], 8), '| det Delta', f(i['detDelta']), 'C11', f(i['C0']), 'det C', f(i['detC']), '| (H3) det', f(i['H3']), '고유값', np.round(i['H3ev'], 5), '%.0fs' % (time.time()-t0))
    np.savez(sys.argv[5], **pack(o))
