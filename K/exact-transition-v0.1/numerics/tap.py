"""상한의 보조정리 (T) 의 검사. 방정식의 매개변수 th = (lam, tau, S) 와 자료가 모두 최적 조건을 만족하는 집합 𝒜 위에서
 (C) 이웃의 지수 R(m) = TAP 값 F_th + 상수 (1차가 아니라 정확히),  (B) 자료의 지수 Ev (나머지 스칼라의 비용 포함) 의 𝒜 위의 헤시안이 게이지 한 방향을 빼고 음의 정부호,
 (A) 임의의 th 에서 ext_a [Ev_th + n F_th] = Gam_n(th, X(th)), X(th) 는 Gam_n 의 X-정류점 (r 은 q 와 다를 수 있음).
𝒜: d_S Phi = 0, F_k(m) = y_k - dPhi/dlam_k, <g_2,u> = -(Phi_rho q + 2 Phi_sig tau).  사용: tap.py 모형 d"""
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'full3.py')).read().split("if __name__ == '__main__'")[0])
def Kfun(l, tau, q):
    one = torch.ones(()); al = (cT*(l*kT*q**(kT-1)+kT*(kT-1)*q**(kT-2)*tau)).sum(); be = (cT*kT*q**(kT-1)).sum()
    return lambda x, p1, z: (cT*(l**2*x**kT+2*l*kT*x**(kT-1)*p1+kT*(kT-1)*x**(kT-2)*p1*p1+kT*x**(kT-1)*z)).sum()-(al**2*(x-q*q)+2*al*be*(p1-q*tau)+be**2*(z-tau**2))/A1
def PhiL(X, S, l):   # TAP 의 결정적 부분. K 의 D0 조건화 항은 S - X 에 대해 1차라 상쇄된다
    K0 = lambda V: (cT*(l**2*V[0]**kT+2*l*kT*V[0]**(kT-1)*V[1]+kT*(kT-1)*V[0]**(kT-2)*V[1]**2+kT*V[0]**(kT-1)*V[2])).sum(); S3 = torch.cat([torch.ones(1), S]); D = S3-X; g = torch.func.grad(K0)(X)
    return .5*torch.log(torch.abs(D[0]*D[2]-D[1]**2))+.5*(K0(S3)-K0(X)-(g*D).sum())-mu*S[0]
def solveS(X, l, S):
    for _ in range(30):
        g = grad(PhiL, 1)(X, S, l); st = torch.linalg.solve(hessian(PhiL, 1)(X, S, l), g); S = S-st
        if float(st.abs().max()) < 1e-14: break
    return S
def point(X, l, tau, S0):
    """𝒜 의 점: (Ev 전체, F_th + 상수, R(m))"""
    S = solveS(X, l, S0); pX, pl = grad(PhiL, 0)(X, S, l), grad(PhiL, 2)(X, S, l); tn = np.r_[l.numpy(), S.numpy(), X[1], X[2], float(tau), X[0]]; q_ = Q_
    _, o = run(f, float(E), q_, tn, True); ep = o['S 고정']['ep']; C = np.array([[X[0]-q_*q_, X[1]-q_*tau], [X[1]-q_*tau, X[2]-tau**2]]); a = np.sqrt(C[0, 0]); b = C[0, 1]/a
    Fk = yT-pl; g2u = -(pX[1]*q_+2*pX[2]*tau); A = torch.tensor([[2*pX[0], pX[1]], [pX[1], 2*pX[2]]]); Cv = torch.tensor(C); l_ = float((l*Fk).sum()+tau*g2u-(A[1]@Cv[:, 1]))   # l = sum lam_k F_k(m) + tau <g_2,u> + <g_2,nu_p>
    gau = float((kT*Fk).sum()-(q_*g2u-(A[1]@Cv[:, 0])))   # 오일러 관계 (자동으로 0 이어야 함)
    p = torch.tensor([np.log(a), b, .5*np.log(C[1, 1]-b*b), l_, float(1-X[0]), float(S[0]-X[1]), float(S[1]-X[2])]); G_ = p[4:]; fe = lambda G: ep(torch.cat([p[:4], G]))
    for _ in range(8): G_ = G_-torch.linalg.solve(hessian(fe)(G_), grad(fe)(G_))
    ev = float(fe(G_)); resp.val.l1 = l_; P = resp.val(f, float(E), q_, tn, np.zeros(3), 0., full=True)
    # 나머지 스칼라: F_k(m), <g_2,u> 를 정하고 비용을 더함. val 이 쓴 행들을 다시 만들어 조건을 보탠다
    fe_ = P.f; K_ = 3; rows = [np.concatenate([fe_.d(P.m[None])[0][fe_.sl[i]] if j == i else np.zeros(fe_.d(P.m[None])[0][fe_.sl[j]].shape) for j in range(K_)]) for i in range(K_)]+[fe_.d(P.m[None], [np.eye(4)[0]])[0]]; val_ = np.r_[Fk.numpy(), float(g2u)]
    D_ = DATA(P, l.numpy()); W = np.array(rows); W = W-(W@np.linalg.pinv(D_, rcond=1e-12))@D_; rs = val_-np.array(rows)@P.a; da = np.linalg.pinv(W, rcond=1e-9)@rs; inc = abs(W@da-rs).max(); P.a = P.a+da
    e_ = .5*np.log(A1)+float((yT**2/2/cT).sum()-(l*yT).sum())+.5; return ev-.5*(da**2).sum(), l_+float(PhiL(X, S, l))+e_, P.R(np.r_[q_, P.m[1:3]][None])[0], gau, inc, S
def DATA(P, l):   # val 의 자료 행 (D0, g_i 의 u 에 수직인 성분, l)
    fe_ = P.f; I = np.eye(4); on = lambda R, i: (lambda Z: (Z.__setitem__((slice(None), fe_.sl[i]), R[:, fe_.sl[i]]), Z)[1])(np.zeros_like(R)); lk = np.zeros(fe_.n)
    for i in range(3): lk[fe_.sl[i]] = l[i]
    u, m_, n_ = I[0], P.m, P.nu; rows = [on(fe_.d(u[None]), i)[0] for i in range(3)]+[fe_.d(u[None], [I[j]])[0] for j in (1, 2, 3)]
    for j in (1, 2, 3): rows += [(lk*fe_.d(m_[None], [I[j]])+fe_.d(m_[None], [n_, I[j]]))[0], fe_.d(m_[None], [I[j]])[0]]
    return np.array(rows+[(lk*fe_.d(m_[None])+fe_.d(m_[None], [n_]))[0]])
if __name__ == '__main__':
    x1, q1 = float(z[0]), float(z[1]); n1 = x1-1; Q_ = q1; T = torch.tensor(t[:K+5]); qs0 = q
    for s_ in np.linspace(0, 1, 9)[1:]: T, gr = solveT(T, qs0+s_*(q1-qs0), n1*s_)
    l0_, S0_, X0_, ta0 = T[:3], T[3:5], torch.cat([torch.tensor([q1]), T[5:7]]), T[7]; G_ = n1*float(Gn(T, q1, n1)); e0, F0, R0, gu, inc, _ = point(X0_, l0_, ta0, S0_)
    print('%s d %g: 기준점 Ev %.6e F %.6e R(m) %.6e | Ev + nF - Gam_n %.1e | 오일러 %.1e 정합 %.1e' % (nm, d, e0, F0, R0, e0+n1*F0-G_, gu, inc), flush=True)
    sc = np.r_[abs(float(X0_[0]-q1*q1)), abs(float(X0_[1]-q1*ta0)), abs(float(X0_[2]-ta0**2)), .1, .1, .1, .1]; rng = np.random.default_rng(1)
    ta_ = float(ta0); aa = np.sqrt(float(X0_[0])-q1*q1); bb = (float(X0_[1])-q1*ta_)/aa; dd = np.sqrt(float(X0_[2])-ta_**2-bb*bb)
    def at(w):   # X 는 C 의 촐레스키 좌표로 옮김 (C 가 특이에 가깝다)
        t_ = ta_+w[6]*sc[6]; a_, b_, d_ = aa*np.exp(w[0]*.3), bb+w[1]*.3*abs(bb), dd*np.exp(w[2]*.3); return point(torch.tensor([a_*a_+q1*q1, a_*b_+q1*t_, b_*b_+d_*d_+t_*t_]), l0_+torch.tensor(w[3:6]*sc[3:6]), torch.tensor(t_), S0_)
    for e in (1e-2, 1e-2, 3e-2): w = rng.normal(size=7)*e; r_ = at(w); print('  (C) 이동 %.0e: Ev %.4e F %.8e R(m) %.8e 차 %.1e | 오일러 %.1e 정합 %.1e' % (e, r_[0], r_[1], r_[2], r_[1]-r_[2], r_[3], r_[4]), flush=True)
    h = float(os.environ.get('HH', 1e-3)); I7 = np.eye(7); J = lambda w: (lambda r_: (r_[0], r_[1]))(at(w)); H = np.zeros((2, 7, 7)); g = np.zeros((2, 7)); c0 = np.array(J(np.zeros(7))); P1 = [np.array(J(h*a)) for a in I7]; M1 = [np.array(J(-h*a)) for a in I7]
    for i in range(7):
        g[:, i] = (P1[i]-M1[i])/2/h; H[:, i, i] = (P1[i]+M1[i]-2*c0)/h/h
        for j in range(i): v_ = (np.array(J(h*(I7[i]+I7[j])))-P1[i]-P1[j]+2*c0-M1[i]-M1[j]+np.array(J(-h*(I7[i]+I7[j]))))/2/h/h; H[:, i, j] = H[:, j, i] = v_
    HJ_ = H[0]+n1*H[1]; dg = np.sqrt(np.abs(np.diag(HJ_))); print('  (B) 기울기 Ev + nF: %.1e (Ev 만 %.1e) | Ev + nF 의 헤시안(대각 정규화) 고유값 %s | Ev 만 %s' % (abs((g[0]+n1*g[1])/dg).max(), abs(g[0]/dg).max(), np.array2string(np.linalg.eigvalsh(HJ_/np.outer(dg, dg)), precision=4), np.array2string(np.linalg.eigvalsh(H[0]/np.outer(dg, dg)), precision=4)), '%.0fs' % (time.time()-T0), flush=True)
