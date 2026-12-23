"""심은 분포에서 TAP 값 F = Lam_{m,nu}(M) + Phi(C(M)) 의 요동 sigma^2 과 복제 예측의 g2 의 비교 (배정밀도, 자동미분).
E(C,l) = u 를 심은 분포에서 C(M) = C, Lam_{m,nu} = l 인 고정점의 기대 개수의 지수 (카츠-라이스)
 = .5 log det C + 1 - .5 log det K'(C) - .5 t' V^-1 t + ext_G[ -log|det G| - tr(A G) - .5 tr(G Sig_C(G)) ] - 2,
 t = (l - l0, -(A M)), A = 2 Phi_X (고정점 방정식의 결정적 계수), V = (l, g 의 span 성분) 의 D0 조건부 공분산.
사용: upper2.py 이름 start.json E [g2]"""
import sys, json, numpy as np, torch; import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path[:0] = ['.', 'above']; from exist_sim import stat, model
from torch.func import jacrev, hessian, grad
torch.set_default_dtype(torch.float64)
def run(co, E, q, t0, only=False):   # only: 지수 함수 ep 만 만들고 정류점 계산은 건너뜀 (full2.py)
    t, res, G0 = stat(co, E, q, torch.tensor(t0)); c0, k0, A1, y0, mu = model(co, E); c, k, y = torch.tensor(c0), torch.tensor(k0.astype(float)), torch.tensor(y0); K = len(c0); l = t[:K]; r0, s0, rh, sg, tau, r = t[K:]
    al = (c*(l*k*q**(k-1)+k*(k-1)*q**(k-2)*tau)).sum(); be = (c*k*q**(k-1)).sum(); kap0 = (c*(l*q**k+k*q**(k-1)*tau)**2).sum(); l0 = (y*(l*q**k+k*q**(k-1)*tau)).sum()
    Kx = lambda x, p1, p2, z: (c*(l**2*x**k+l*k*x**(k-1)*(p1+p2)+k*(k-1)*x**(k-2)*p1*p2+k*x**(k-1)*z)).sum()
    K0 = lambda X: Kx(X[0], X[1], X[1], X[2]); one = torch.ones(())
    def Phi(X, S): D = torch.stack([one-X[0], S[0]-X[1], S[1]-X[2]]); return .5*torch.log(torch.abs(D[0]*D[2]-D[1]**2))+.5*(K0(torch.stack([one, S[0], S[1]]))-K0(X)-(grad(K0)(X)*D).sum())-mu*S[0]
    S0 = torch.stack([r0, s0]); X0 = torch.stack([r, rh, sg])
    def PhiE(X):   # S 를 소거 (정류점에서 뉴턴, 4차 도함수까지 맞도록 3번)
        S = S0
        for _ in range(3): S = S-torch.linalg.solve(hessian(Phi, 1)(X, S), grad(Phi, 1)(X, S))
        return Phi(X, S)
    def ker(a, b):   # a, b: (2,3) = (m_p, nu_p) 를 u 에 수직인 3차원 좌표로
        g = a@b.T; x = g[0, 0]+q*q; p1 = g[0, 1]+q*tau; p2 = g[1, 0]+q*tau; z = g[1, 1]+tau**2; return Kx(x, p1, p2, z)-kap0-((al*a[0]+be*a[1])*(al*b[0]+be*b[1])).sum()/A1
    out = {}
    De = torch.stack([one-r, r0-rh, s0-sg])
    for nm, P in (('S 고정', lambda X: Phi(X, S0)), ('S 소거', PhiE)):
        def core(w, X, a, b, d, P=P):   # P 를 여기서 묶는다 (안 묶으면 반복문이 끝난 뒤 마지막 판본이 쓰인다)
            z = torch.zeros(()); M = torch.stack([torch.stack([a, z, z]), torch.stack([b, d, z])])
            f = grad(P)(X); A = torch.stack([torch.stack([2*f[0], f[1]]), torch.stack([f[1], 2*f[2]])]); kg = jacrev(ker, 0)(M, M).reshape(6); kk = jacrev(jacrev(ker, 1), 0)(M, M).reshape(6, 6); i = [0, 1, 3, 4]; Kp = kk[[2, 5]][:, [2, 5]]
            V = torch.cat([torch.cat([ker(M, M).reshape(1, 1), kg[i][None]], 1), torch.cat([kg[i][:, None], kk[i][:, i]], 1)]); tg = torch.cat([(w[3]-l0).reshape(1), -(A@M)[:, :2].reshape(4)])
            L11 = k*(k-1)*c*X[0]**(k-2); L12 = k*(k-1)*c*(k-2)*X[0]**(k-3)*X[1]; L22 = k*(k-1)*c*((k-2)*(k-3)*X[0]**(k-4)*X[1]**2+(k-2)*X[0]**(k-3)*X[2]); vY = L11.sum(); cv = (l*L11+L12).sum(); vX = (l*l*L11+2*l*L12+L22).sum()
            g1, g2, g3 = w[4:]; tr = vX*g1*g1+4*cv*g1*g2+2*vY*g1*g3+2*vY*g2*g2; Om = -torch.log(torch.abs(g1*g3-g2*g2))-(A[0, 0]*g1+2*A[0, 1]*g2+A[1, 1]*g3)-.5*tr-2
            return torch.log(a*d)-.5*torch.logdet(Kp)+1-.5*(tg*torch.linalg.solve(V, tg)).sum()+Om, V[0, 0]
        def Ex(w, core=core):   # w = (r, rho, sig, l, G11, G12, G22)
            X = w[:3]; c11, c12, c22 = X[0]-q*q, X[1]-q*tau, X[2]-tau**2; a = torch.sqrt(c11); b = c12/a; return core(w, X, a, b, torch.sqrt(c22-b*b))
        toX = lambda p: torch.stack([torch.exp(2*p[0])+q*q, torch.exp(p[0])*p[1]+q*tau, p[1]**2+torch.exp(2*p[2])+tau**2])
        ep = lambda p, core=core, toX=toX: core(p, toX(p), torch.exp(p[0]), p[1], torch.exp(p[2]))[0]   # 촐레스키 좌표 (log a, b, log d, l, G): 특이에 가까운 C 에서도 조건수가 좋다
        if only: out[nm] = dict(ep=ep, toX=toX); continue
        e = lambda w, Ex=Ex: Ex(w)[0]; w0 = torch.cat([X0, (G0-P(X0)).reshape(1), De])   # l 의 초기값은 F = G* 로 놓고 정류점으로 옮김
        g = grad(e)(w0); w0 = w0.clone(); H = hessian(e)(w0); w0[3] -= g[3]/H[3, 3]; g = grad(e)(w0); H = hessian(e)(w0); v = torch.cat([grad(P)(X0), one.reshape(1), torch.zeros(3)]); sig2 = -(v*torch.linalg.solve(H, v)).sum()
        Hs = H[:4, :4]-H[:4, 4:]@torch.linalg.solve(H[4:, 4:], H[4:, :4]); D_ = torch.sqrt(torch.abs(torch.diag(Hs))); ev = torch.linalg.eigvalsh(Hs/torch.outer(D_, D_))
        a_ = torch.sqrt(X0[0]-q*q); b_ = (X0[1]-q*tau)/a_; p0 = torch.cat([torch.stack([torch.log(a_), b_, .5*torch.log(X0[2]-tau**2-b_*b_)]), w0[3:]])
        for _ in range(3): p0 = p0-torch.linalg.solve(hessian(ep)(p0), grad(ep)(p0))
        Hp = hessian(ep)(p0); vp = grad(lambda p: p[3]+P(toX(p)))(p0); dp = -torch.linalg.solve(Hp, vp); s2p = float(vp@dp)
        out[nm] = dict(ep=ep, p0=p0, dp=dp, s2p=s2p, toX=toX, e=e, w0=w0, dir=-torch.linalg.solve(H, v), E=float(e(w0)), grad=float((g.abs()*torch.cat([D_**-1, torch.ones(3)])).max()), TAP=float(w0[3]+P(X0)), G=G0, sig2=float(sig2), varl=float(Ex(w0)[1]), var_l_only=float(-1/H[3, 3]), eig=[float(x) for x in ev])
    return res, out
if __name__ == '__main__':
    from rsb1 import MODS, Mod, M; import glob
    ST = dict(B='modelB/start.json', C='general/m/k20_56_14/start.json', D='general/m/k12_55_12/start.json')
    for nm in sys.argv[1]:
        co, Ec, q = MODS[nm]; m = Mod(co); rr = m.coef(M(Ec), M(q)); f = {a: float(b) for a, b in m.co.items()}
        if nm == 'A':
            from exist_sim import start; t0 = start().numpy(); f0 = {2: .6, 3: .36, 8: .04}; q0, E0 = .5, 1.571; from conv import solve; o = solve('A5')
            for s in np.linspace(0, 1, 11): t0 = stat(f, E0+s*(float(Ec)-E0), q0+s*(float(rr['q'])-q0), torch.tensor(t0))[0].numpy()
        else: d = json.load(open(ST[nm])); t0 = np.array(d['t'])
        E, qe, t = float(Ec), float(rr['q']), t0
        for dE in ((0., -.0005, .0005) if nm in "AB" else (0., -.004, .004)):
            # q* 는 T(q,q) 의 정류점 (coef 는 E 를 임의로 받을 수 있다). s''(1) = g2 + 2G 를 sigma^2 과 비교
            for s in np.linspace(0, 1, 5 if dE else 1): e = float(Ec)+dE*s if dE else float(Ec); r2 = m.coef(M(e), M(qe)); qe = float(r2['q']); t = stat(f, e, qe, torch.tensor(t))[0].numpy()
            res, out = run(f, e, qe, t); s2 = float(r2['g2']+2*r2['G']); c, k, A1, y, mu = model(f, e); K = len(c); dc = .5*np.log(A1)+(y**2/2/c).sum()-(t[:K]*y).sum(); print(nm, 'E %.6f q* %.6f' % (e, qe), 'G 잔차 %.1e G %.6f 복제 %.6f' % (res, out['S 고정']['G'], float(r2['G'])), "| s''(1) %.10f" % s2, flush=True)
            for a, o in out.items(): print('  %s: E(C*) %.1e 기울기 %.1e | G - TAP - 상수 %.2e | sigma^2 %.10f (상대차 %.1e) | 촐레스키 좌표 상대차 %.1e | Var(l) %.6f | 최대 고유값 %.3e' % (a, o['E'], o['grad'], o['G']-o['TAP']-dc, o['sig2'], o['sig2']/s2-1, o['s2p']/s2-1, o['varl'], max(o['eig'])), flush=True)
            if dE: qe, t = float(rr['q']), t0
