"""두 점 u, v (저마다 심은 고정점의 자료 (u,m,nu), (v,m',nu')) 의 결합 지수의 겹침 W (3x3, W_ab = <a_u, b_v>) 에 대한 2차 형식.
 Psi(W) = -.5 tr(Gr^-1 W Gr^-1 W') + .5 tr(Ga^-1 P Ga^-1 P') + tr(S W S W') - (쌍대 원소와 상대의 자료의 공분산의 제곱, 두 쪽의 자료가 결합된 채로),  P = 2 c_2 B W B',
 Gr: (u,m,nu) 의 그람 행렬, Ga: 수직 방향 (dF(u), g1, g2) 의 공분산, B: 그 차수 2 부분, S: 자료의 쌍대 원소 L 의 차수 2 부분의 이차형식.
 차수 k >= 3 은 W 의 3차 이상(또는 자료의 편차 x W^2)으로만 들어간다. 검사: v 가 자료 없는 점일 때(3x1)의 2차 형식 대 R_pl 의 원점 근방, 그리고 W 의 정확한 결합 지수의 유한 차분."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from upper2 import *; from rsb1 import MODS, Mod, M; from cover_pl import PL
nm = sys.argv[1]; co, Ec, q0 = MODS[nm]; f = {a: float(b) for a, b in co.items()}; m_ = Mod(co); q = float(m_.coef(M(Ec), M(q0))['q'])
if nm == 'A':
    from exist_sim import start; t = start().numpy()
    for s in np.linspace(0, 1, 11): t = stat(f, 1.571+s*(float(Ec)-1.571), .5+s*(q-.5), torch.tensor(t))[0].numpy()
else: t = json.load(open(dict(B='modelB/start.json', C='general/m/k20_56_14/start.json', D='general/m/k12_55_12/start.json')[nm]))['t']
t = stat(f, float(Ec), q, torch.tensor(t))[0].numpy(); p = PL(f, float(Ec), q, t, 2); c2 = p.c[0]; A = p.A; assert p.k[0] == 2
U = np.stack([np.eye(4)[0], p.m, p.nu])[:, :3]   # 행: u, m, nu 의 좌표
Gr = U@U.T; Ga = p.Pp; l2 = p.l[0]; B = np.array([[1, 0, 0], [0, l2, 1], [0, 1, 0.]])
def quad2(a):   # 특징 벡터의 차수 2 부분 -> 대칭행렬 Q, L_2(x) = x'Qx (공분산으로는 <L, F_2(x)>)
    e = p.f.a[0]; w = p.f.w[0]; v = a[p.f.sl[0]]; Q = np.zeros((4, 4))
    for ex, ww, vv in zip(e, w, v):
        i = np.nonzero(ex)[0]
        if len(i) == 1: Q[i[0], i[0]] = ww*vv
        else: Q[i[0], i[1]] = Q[i[1], i[0]] = ww*vv/2
    return Q
Q2 = quad2(p.a)[:3, :3]; print(nm, 'e 성분', abs(quad2(p.a)[3]).max()); Ui = np.linalg.inv(U)
S = Ui.T@Q2@Ui/np.sqrt(c2)/1.   # x'Q x = sum S_ab <a,x><b,x> * sqrt(c2)
Gi, Gai = np.linalg.inv(Gr), np.linalg.inv(Ga)
def Psi(W, Uv, Gav, Bv, Sv):
    """Uv: v 쪽 틀의 좌표(행). 끝 항: u 의 자료 i 의 방향 x in span V 와 v 의 자료 j 의 방향 y in span U 는 F_2 의 대칭 때문에 W = 0 에서도 공분산 2 c_2 <b_i,y><b_j,x> 를 가진다."""
    Gv = Uv@Uv.T; P = 2*c2*B@W@Bv.T; Gvi = np.linalg.inv(Gav); bu, bv = B@U, Bv@Uv; n, du, nv, dv = len(B), U.shape[1], len(Bv), Uv.shape[1]
    RX = 2*np.sqrt(c2)*B@W@Sv@Uv; RZ = 2*np.sqrt(c2)*Bv@W.T@S@U   # (i,x), (j,y)
    X = 2*c2*np.einsum('iy,jx->ixjy', bu, bv).reshape(n*dv, nv*du); C = np.block([[np.kron(Ga, np.eye(dv)), X], [X.T, np.kron(Gav, np.eye(du))]]); R = np.r_[RX.ravel(), RZ.ravel()]
    assert np.linalg.eigvalsh(C)[0] > 0; return -.5*np.trace(Gi@W@np.linalg.inv(Gv)@W.T)+.5*np.trace(Gai@P@Gvi@P.T)+np.trace(S@W@Sv@W.T)-.5*R@np.linalg.solve(C, R)
def mat(fun, sh):
    n = sh[0]*sh[1]; E = np.eye(n).reshape(n, *sh); return np.array([[(fun(E[i]+E[j])-fun(E[i]-E[j]))/4 for j in range(n)] for i in range(n)])
# 검사 1: v 가 맨 점
B0 = np.linalg.pinv(np.array([[1.]])); one = np.array([[1.]]); K = len(p.c); I = np.eye(4); fu = p.f; on = lambda R, i: (lambda Z: (Z.__setitem__(fu.sl[i], R[fu.sl[i]]), Z)[1])(np.zeros_like(R)); D0 = np.array([on(fu.d(I[:1])[0], i) for i in range(K)]+[fu.d(I[:1], [I[j]])[0] for j in (1, 2, 3)]); a0 = np.linalg.pinv(D0)@np.r_[p.y, 0, 0, 0]; sv = quad2(a0)[0, 0]/np.sqrt(c2)
H1 = mat(lambda W: Psi(W, one, np.array([[A]]), one, np.array([[sv]])), (3, 1)); Hz = np.linalg.inv(U).T; h = 2e-3; pts = []
def Rz(z): return p.R(np.array([z]))[0]
HR = np.array([[(Rz(h*(I[i]+I[j])[:3])-Rz(h*(I[i]-I[j])[:3])-Rz(h*(-I[i]+I[j])[:3])+Rz(-h*(I[i]+I[j])[:3]))/8/h/h for j in range(3)] for i in range(3)]); H1z = U.T@H1@U; print('  검사 1 (맨 점의 원점 근방 2차 형식, 최대 상대차) %.1e' % (abs(H1z-HR).max()/abs(HR).max()), '| 고유값', np.linalg.eigvalsh(HR))
H = mat(lambda W: Psi(W, U, Ga, B, S), (3, 3)); N = mat(lambda W: .5*np.trace(Gi@W@Gi@W.T), (3, 3)); from scipy.linalg import eigh; ev, X = eigh(H, N); W = X[:, -1].reshape(3, 3)
print('  Psi 의 부피 항에 대한 상대 고유값 (모두 음수이어야 함):', np.round(ev, 5)); print('  가장 약한 방향 W (u.v 대비):', np.round(W/abs(W).max(), 4).tolist()); r = H[0, 1:]; rest = H[1:, 1:]; print('  q\' = u.v 를 고정하고 나머지를 최적화한 계수 %.6f, 나머지 블록의 상대 최대 고유값 %.5f' % (H[0, 0]-r@np.linalg.solve(rest, r), eigh(rest, N[1:, 1:])[0][-1]))
# (H2') : 심은 자료 아래에서 F_2 의 GOE 행렬 M 의 이탈 고유값이 없을 조건. det[ Gr - x Th + x^2 (Gr - Gm) ] 의 영점이 닫힌 단위원판 밖. u 만 쓰면 원고 (H2) 의 1 - m x + (1-s) x^2.
def zeros(U_, B_, Ga_, Q_):
    G_ = U_@U_.T; Th = U_@Q_@U_.T/np.sqrt(c2/2); Gm = G_-2*c2*G_@B_.T@np.linalg.inv(Ga_)@B_@G_; n = len(G_); X = np.exp(2j*np.pi*np.arange(4*n)/(4*n)); v = [np.linalg.det(G_-x*Th+x*x*(G_-Gm)) for x in X]; c_ = np.fft.fft(v)/(4*n); c_ = c_[:2*n+1]; r = np.roots(c_[::-1]); return r[np.argsort(abs(r))], np.linalg.eigvalsh(Gm)
r1, g1 = zeros(np.array([[1., 0, 0]]), one, np.array([[A]]), quad2(a0)[:3, :3]); y2 = p.y[0]; print('  (H2) u 만: 최소 |영점| %.6f, 원고의 식 %.6f' % (abs(r1[0]), min(abs(np.roots([2*c2/A, -y2/np.sqrt(c2/2), 1])))))
r3, g3 = zeros(U, B, Ga, Q2); print("  (H2') 세 벡터: |영점|", np.round(abs(r3), 5), '| Gm 고유값', g3)
