"""겹침 점화식 C -> Phi(C) = Delta K'(U + C) Delta (C_0 = 0) 의 단조성, 볼록성, 수렴 기준 s = rho(DPhi(C*)). 심은 모형의 겹침 점화식."""
import sys, json, numpy as np, torch
from chain2 import Chain2
torch.set_default_dtype(torch.float64); J = torch.autograd.functional.jacobian; HH = torch.autograd.functional.hessian
pw = lambda a, x, n: 0. if a == 0 else a*x**n
def Kp(c, k, l, X, al=0., be=0., A=1.):
    """K'(X) = sum k c_k V_k Lambda_k(X) V_k^T - (al,be)(al,be)^T/A. X 는 대칭이 아니어도 된다(교차 겹침 <M_i, M'_j>)."""
    r, p1, p2, s = X[0, 0], X[0, 1], X[1, 0], X[1, 1]; out = np.zeros((2, 2))
    for ck, j, lk in zip(c, k, l):
        L = np.array([[r**(j-1), pw(j-1, r, j-2)*p1], [pw(j-1, r, j-2)*p2, pw((j-1)*(j-2), r, j-3)*p1*p2+pw(j-1, r, j-2)*s]]); V = np.array([[lk, 1.], [1., 0.]]); out += j*ck*V@L@V.T
    return out-np.outer([al, be], [al, be])/A
def solve(nm):
    d = json.load(open('lowerX_%s.json' % nm)); co = {int(a): b for a, b in d['co'].items()}; ab = np.array(d['ab']); C = Chain2(co, d['E'], d['q'], ab, d['tau'], 2); K = len(co); q = d['q']; A, mu = C.A, C.mu
    c, k, y = torch.tensor(C.c), torch.tensor(C.k, dtype=torch.float64), torch.tensor(C.y); lam = np.array([(a[0][0]-a[1][1])/a[0][1] for a in ab]); dd = ab[0, 1, 1]; e = ab[0, 1, 0]-dd*lam[0]
    def Kf(l, x, p, z, tau):
        al = (c*(l*k*q**(k-1)+k*(k-1)*q**(k-2)*tau)).sum(); be = (c*k*q**(k-1)).sum()
        return (c*(l**2*x**k+2*l*k*x**(k-1)*p+k*(k-1)*x**(k-2)*p*p+k*x**(k-1)*z)).sum()-(al**2*(x-q*q)+2*al*be*(p-q*tau)+be**2*(z-tau**2))/A
    def G(t):
        l, (r0, s0, rh, sg, tau, r) = t[:K], t[K:]; D = torch.stack([torch.stack([1-r, r0-rh]), torch.stack([r0-rh, s0-sg])]); CC = torch.stack([torch.stack([r-q*q, rh-q*tau]), torch.stack([rh-q*tau, sg-tau**2])])
        return .5*torch.log(-A*torch.det(D))+.5*torch.trace(torch.linalg.solve(D, CC))+.5+.5*(Kf(l, torch.ones(()), r0, s0, tau)-Kf(l, r, rh, sg, tau))+(y*(l*q**k+k*q**(k-1)*tau)).sum()-(l*y).sum()-mu*r0+(y**2/(2*c)).sum()
    # 초기 rho, sig: C* = Delta K' Delta 에서 r 고정, 최소제곱
    from scipy.optimize import least_squares
    De = np.array([[1-d['rs'], dd], [dd, e]]); r = d['rs']; tau = d['tau']; al = float((C.c*(lam*C.k*q**(C.k-1.)+C.k*(C.k-1)*q**(C.k-2.)*tau)).sum()); be = float((C.c*C.k*q**(C.k-1.)).sum())
    f = lambda z: (lambda X: (X-np.outer([q, tau], [q, tau])-De@Kp(C.c, C.k, lam, X, al, be, A)@De)[[0, 0, 1], [0, 1, 1]])(np.array([[r, z[0]], [z[0], z[1]]])); z = least_squares(f, [q*tau, tau*tau+1e-5], xtol=1e-15, ftol=1e-15, x_scale=[1e-3, 1e-5]).x
    t = torch.tensor(np.r_[lam, z[0]+dd, z[1]+e, z[0], z[1], tau, r])
    for i in range(40):
        st = torch.linalg.lstsq(HH(G, t), J(G, t).unsqueeze(1), driver='gelsd').solution[:, 0]; t = t-st
        if st.abs().max() < 1e-14: break
    l = t[:K].numpy(); r0, s0, rh, sg, tau, r = [float(x) for x in t[K:]]; al = float((C.c*(l*C.k*q**(C.k-1.)+C.k*(C.k-1)*q**(C.k-2.)*tau)).sum())
    return dict(c=C.c, k=C.k, l=l, De=np.array([[1-r, r0-rh], [r0-rh, s0-sg]]), Xs=np.array([[r, rh], [rh, sg]]), U=np.outer([q, tau], [q, tau]), al=al, be=be, A=A, res=float(J(G, t).abs().max()), G=float(G(t)), T=d['T'], r=r, q=q)
def study(nm):
    o = solve(nm); P = lambda X: o['De']@Kp(o['c'], o['k'], o['l'], X, o['al'], o['be'], o['A'])@o['De']; Cs = o['Xs']-o['U']; bs = [np.array([[1, 0], [0, 0.]]), np.array([[0, 1], [1, 0.]]), np.array([[0, 0], [0, 1.]])]; h = 1e-6
    DP = lambda C: np.array([[(((P(o['U']+C+h*S*b)-P(o['U']+C-h*S*b))/(2*h*S))[i, j]) for b, S in zip(bs, (1, .1, .01))] for i, j in ((0, 0), (0, 1), (1, 1))]); s = max(abs(np.linalg.eigvals(DP(Cs))))
    C = np.zeros((2, 2)); hist = []; mono = 1.; below = 1.
    for i in range(6000):
        Cn = P(o['U']+C); sc = np.diag([1, 1/max(np.sqrt(Cs[1, 1]), 1e-12)]); mono = min(mono, np.linalg.eigvalsh(sc@(Cn-C)@sc)[0]); below = min(below, np.linalg.eigvalsh(sc@(Cs-Cn)@sc)[0]); C = Cn; hist.append(C[0, 0])
        if i > 5 and abs(hist[-1]-hist[-2]) < 1e-15: break
    rate = (Cs[0, 0]-hist[80])/(Cs[0, 0]-hist[79]) if len(hist) > 81 else np.nan
    print('%-6s q %.4f r* %.5f 정류잔차 %.0e G-T %.0e | C* 고유값 %s det Delta %.4f | s = %.5f | 극한 r %.6f (걸음 %d) 80걸음째 수축비 %.5f | 증분 최소고유값 %.0e, C*-C_i 최소고유값 %.0e | 고정점 잔차 %.0e' % (nm, o['q'], o['r'], o['res'], o['G']-o['T'], np.linalg.eigvalsh(Cs), np.linalg.det(o['De']), s, C[0, 0]+o['q']**2, i+1, rate, mono, below, abs(P(o['Xs'])-Cs).max()), flush=True); return o
def rand():
    rng = np.random.default_rng(0); w1 = w2 = 1.
    for _ in range(20000):
        K = rng.integers(1, 5); k = rng.choice(np.arange(2, 13), K, replace=False); c = rng.random(K); l = rng.normal(size=K)*2; a, b = rng.normal(size=(2, 2, 2)); b = b*10**rng.uniform(-3, 0); X, D = .3*a@a.T, .3*b@b.T
        f0, f1 = Kp(c, k, l, X), Kp(c, k, l, X+D); n = np.trace(f1); w1 = min(w1, np.linalg.eigvalsh(f1-f0)[0]/n); h = 1e-4; d1 = (Kp(c, k, l, X+D*(1+h))-Kp(c, k, l, X+D*(1-h)))/(2*h); w2 = min(w2, np.linalg.eigvalsh(f0-f1+d1)[0]/n)
    print('무작위 20000회: K\'(X+D)-K\'(X) 최소고유값/대각합 %.1e, 볼록성 f(0)-f(1)+f\'(1) %.1e (0 이상이어야 함)' % (w1, w2))
def planted(nm):
    """심은 모형에서 교차 겹침 E_i = <M_i, M*>, 자기 겹침 X_ij 를 가정 없이 따로 전개."""
    o = solve(nm); f = lambda X: Kp(o['c'], o['k'], o['l'], X, o['al'], o['be'], o['A']); De, U = o['De'], o['U']; Ks = f(o['Xs']); Cs = o['Xs']-U; Ki = np.linalg.inv(Ks); n = 40; E = [U]; S = {(0, 0): U}; B = Ki@np.linalg.inv(De)   # 신호: h_i = K'(E_i) Ki h*, h* = De^-1 M*
    for i in range(n):
        E.append(U+De@f(E[i])@B@Cs)
        for j in range(i+1): Y = U+De@(f(E[i])@B@Cs@B.T@f(E[j]).T+f(S[(i, j)])-f(E[i])@Ki@f(E[j]).T)@De; S[(i+1, j+1)] = Y; S[(j+1, i+1)] = Y.T
        S[(i+1, 0)] = S[(0, i+1)] = U
    C = [np.zeros((2, 2))]
    for i in range(n): C.append(De@f(U+C[-1])@De)
    print(nm, '심은 모형: max|E_i-X_i| %.1e, max|X_ij - X_min(i,j)| %.1e, |M_n-M*|^2 의 m 성분 n=10,20,40: %s' % (max(abs(E[i]-U-C[i]).max() for i in range(n+1)), max(abs(S[(i, j)]-U-C[min(i, j)]).max() for i in range(n+1) for j in range(n+1)), ['%.2e' % (Cs-C[i])[0, 0] for i in (10, 20, 40)]))
if __name__ == '__main__':
    rand()
    for nm in ('C5', 'C645', 'A5', 'A572', 'A572b', 'C35'):
        try: study(nm)
        except Exception as ex: print(nm, repr(ex))
    for nm in ('C5', 'A572'): planted(nm)
