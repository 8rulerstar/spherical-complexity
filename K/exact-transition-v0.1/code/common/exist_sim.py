"""유한 N 실제 모형(차수 2,3): u 를 조건으로 준 가우스 장에서 사슬(AMP)을 돌리고, 그 끝에서 뉴턴법으로 F_TAP 의 정류점을 찾아 거리와 부호를 본다."""
import sys, json, time, numpy as np, torch
from conv import Kp
torch.set_default_dtype(torch.float64); J = torch.autograd.functional.jacobian; HH = torch.autograd.functional.hessian
def model(co, E):
    c = np.array(list(co.values()), float); k = np.array(list(co)); A = (k*c).sum(); B = (k*(k-1)*c).sum(); b = E/(c.sum()+A*A/(B-A)); d = b*A/(B-A); y = c*(b+k*d); return c, k, A, y, (k*y).sum()
def stat(co, E, q, t):
    c0, k0, A, y0, mu = model(co, E); c, k, y = map(torch.tensor, (c0, k0.astype(float), y0)); K = len(c0)
    def Kf(l, x, p, z, tau):
        al = (c*(l*k*q**(k-1)+k*(k-1)*q**(k-2)*tau)).sum(); be = (c*k*q**(k-1)).sum(); return (c*(l**2*x**k+2*l*k*x**(k-1)*p+k*(k-1)*x**(k-2)*p*p+k*x**(k-1)*z)).sum()-(al**2*(x-q*q)+2*al*be*(p-q*tau)+be**2*(z-tau**2))/A
    def G(t):
        l, (r0, s0, rh, sg, tau, r) = t[:K], t[K:]; D = torch.stack([torch.stack([1-r, r0-rh]), torch.stack([r0-rh, s0-sg])]); CC = torch.stack([torch.stack([r-q*q, rh-q*tau]), torch.stack([rh-q*tau, sg-tau**2])])
        return .5*torch.log(-A*torch.det(D))+.5*torch.trace(torch.linalg.solve(D, CC))+.5+.5*(Kf(l, torch.ones(()), r0, s0, tau)-Kf(l, r, rh, sg, tau))+(y*(l*q**k+k*q**(k-1)*tau)).sum()-(l*y).sum()-mu*r0+(y**2/(2*c)).sum()
    for i in range(40):
        st = torch.linalg.lstsq(HH(G, t), J(G, t).unsqueeze(1), driver='gelsd', rcond=1e-11).solution[:, 0]; t = t-st
        if st.abs().max() < 1e-13: break
    return t, float(J(G, t).abs().max()), float(G(t))
def start():
    """A5(2,3,8) 의 해에서 c_8 -> 0, c_3 -> .4 로 이어 간다."""
    from conv import solve
    o = solve('A5'); D, X, U = o['De'], o['Xs'], o['U']; t = torch.tensor(np.r_[o['l'], X[0, 1]+D[0, 1], X[1, 1]+D[1, 1], X[0, 1], X[1, 1], np.sqrt(U[1, 1])*np.sign(U[0, 1]), X[0, 0]]); return t
if __name__ == '__main__':
    N, n, seeds = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); E, q = float(sys.argv[4]), float(sys.argv[5]); co = {2: .3, 3: .7}; t = torch.tensor([0.16424, 0.14109, 0.50597, -0.09254, 0.02045, 0.00167, 0.04062, 0.28569])   # 출발값: exist_scan.py 0.3
    t, res, g = stat(co, E, q, t); c, k, A, y, mu = model(co, E); l = t[:2].numpy(); r0, s0, rh, sg, tau, r = map(float, t[2:]); De = np.array([[1-r, r0-rh], [r0-rh, s0-sg]]); U = np.outer([q, tau], [q, tau]); X = np.array([[r, rh], [rh, sg]]); al = (c*(l*k*q**(k-1.)+k*(k-1)*q**(k-2.)*tau)).sum(); be = (c*k*q**(k-1.)).sum(); f0 = lambda Y: Kp(c, k, l, Y)
    f = lambda Y: Kp(c, k, l, Y, al, be, A); bs = [np.array([[1, 0], [0, 0.]]), np.array([[0, 1], [1, 0.]]), np.array([[0, 0], [0, 1.]])]; DP = np.array([[(De@(f(X+1e-6*b)-f(X-1e-6*b))@De/2e-6)[i, j] for b in bs] for i, j in ((0, 0), (0, 1), (1, 1))]); s = max(abs(np.linalg.eigvals(DP))); C = np.zeros((2, 2))
    for i in range(n): C = De@f(U+C)@De
    print('모형 .3/.7(2,3) E %.3f q %.2f r* %.4f 정류잔차 %.0e G %.3e s %.4f detDelta %.3f | 사슬 %d걸음 예측 C*-C_n (m성분) %.2e' % (E, q, r, res, g, s, np.linalg.det(De), n, (X-U-C)[0, 0]), flush=True)
    ct, kt, lt = map(torch.tensor, (c, k.astype(float), l)); S0 = torch.tensor([1., r0, s0])
    def Phi(x):
        r_, p_, s_ = x; D = S0-x; K0 = lambda x, p, z: (ct*(lt**2*x**kt+2*lt*kt*x**(kt-1)*p+kt*(kt-1)*x**(kt-2)*p*p+kt*x**(kt-1)*z)).sum()
        kd = torch.stack([(ct*(lt**2*kt*r_**(kt-1)+2*lt*kt*(kt-1)*r_**(kt-2)*p_+kt*(kt-1)*(kt-2)*r_**(kt-3)*p_*p_+kt*(kt-1)*r_**(kt-2)*s_)).sum(), (ct*(2*lt*kt*r_**(kt-1)+2*kt*(kt-1)*r_**(kt-2)*p_)).sum(), (ct*kt*r_**(kt-1)).sum()]); return .5*torch.log(torch.abs(D[0]*D[2]-D[1]**2))+.5*(K0(*S0)-K0(*x)-(kd*D).sum())
    ok = 0
    for sd in range(seeds):
        t0 = time.time(); rng = np.random.default_rng(sd); W2 = rng.normal(size=(N, N)); W2 = (W2+W2.T)/2*np.sqrt(c[0]/N); W3 = rng.normal(size=(N, N, N)); W3 = sum(W3.transpose(p) for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)))/6*np.sqrt(c[1]/N)   # |x|=1 좌표, F/N 스케일
        e0 = np.eye(N)[0]; g2 = 2*W2@e0; g3 = 3*(W3@e0)@e0; f2, f3 = g2@e0/2, g3@e0/3; gp = g2+g3; gp[0] = 0; sy = lambda a, b: (np.outer(a, b)+np.outer(b, a))/2
        W2 = W2+(y[0]-f2)*np.outer(e0, e0)-(2*c[0]/A)*sy(e0, gp); E2 = np.outer(e0, e0); W3 = W3+(y[1]-f3)*np.einsum('i,j,k->ijk', e0, e0, e0)-(3*c[1]/A)*(np.einsum('ij,k->ijk', E2, gp)+np.einsum('ik,j->ijk', E2, gp)+np.einsum('jk,i->ijk', E2, gp))/3
        def grads(m, nu): T = W3@m; Tn = W3@nu; return np.stack([l[0]*2*W2@m+l[1]*3*T@m+2*W2@nu+6*Tn@m, 2*W2@m+3*T@m])
        M = np.stack([q*e0, tau*e0]); Mo = None; u0 = np.array([q, tau])
        for i in range(n):
            g_ = grads(*M)
            if Mo is not None: Y = M@Mo.T; h = 1e-5; g_ = g_-((f0(Y+h*De)-f0(Y-h*De))/(2*h))@(Mo)
            g_[:, 0] = 0; Mo = M; M = De@g_; M[:, 0] = u0
        def FH(M):
            m, nu = M; x = torch.tensor([m@m, m@nu, nu@nu]); d1 = J(Phi, x).numpy(); d2 = HH(Phi, x).numpy(); G = grads(m, nu); G = np.r_[G[0]+2*d1[0]*m+d1[1]*nu, G[1]+d1[1]*m+2*d1[2]*nu]; I = np.eye(N); Y = 2*W2+6*W3@m; Xx = l[0]*2*W2+l[1]*6*W3@m+6*W3@nu
            H = np.block([[Xx+2*d1[0]*I, Y+d1[1]*I], [Y+d1[1]*I, 2*d1[2]*I]]); B = np.stack([np.r_[2*m, 0*m], np.r_[nu, m], np.r_[0*m, 2*nu]]); H = H+B.T@d2@B; idx = np.r_[1:N, N:2*N]; return G, H, idx
        idx = np.r_[1:N, N+1:2*N]; Mc = M.copy(); G, H, _ = FH(Mc); n0 = np.linalg.norm(G[idx]); 
        for it in range(25):
            if not np.isfinite(H).all() or abs(Mc).max() > 1e3: break
            st = np.linalg.solve(H[np.ix_(idx, idx)], G[idx]); v = np.zeros(2*N); v[idx] = st; Mc = Mc-v.reshape(2, N); G, H, _ = FH(Mc)
            if np.linalg.norm(G[idx]) < 1e-11: break
        if not np.isfinite(H).all() or abs(Mc).max() > 1e3: print(' N=%d 표본 %d: 발산' % (N, sd)); continue
        ev = np.linalg.eigvalsh(H[np.ix_(idx, idx)]); good = np.linalg.norm(G[idx]) < 1e-9 and np.linalg.norm(Mc-M) < .1 and (ev < 0).sum() == N-1; ok += good; print(' N=%d 표본 %d: 사슬 끝 |grad| %.3f 겹침 r %.3f (예측 %.3f) | 뉴턴 %d회 잔차 %.0e, 정류점 r %.3f, |M_n-M^|_m %.3f, 음/양 고유값 수 %d/%d, 0 주위 (%.4f, %.4f), nu 블록 최소 %.3f | %.0fs' % (N, sd, n0, M[0]@M[0], (U+C)[0, 0], it+1, np.linalg.norm(G[idx]), Mc[0]@Mc[0], np.linalg.norm(Mc[0]-M[0]), (ev < 0).sum(), (ev > 0).sum(), ev[ev < 0].max(), ev[ev > 0].min(), np.linalg.eigvalsh(H[N+1:, N+1:])[0], time.time()-t0), flush=True)
    print('성공(뉴턴 수렴, 사슬 끝에서 거리 .1 미만, 음 고유값 N-1개): N=%d %d/%d' % (N, ok, seeds))
