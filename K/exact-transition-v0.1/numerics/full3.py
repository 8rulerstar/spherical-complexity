"""유한한 n = x-1 에서 정확한 등식의 직접 대조. Gam_n 의 정류점 Th_n = (lam, r0, s0, rho, sig, tau) (r = q = 1RSB 의 q) 를 풀고, 그 매개변수로 만든 중심의 자료 (C_n, l_n) 에서
 (1) ext Gam_n = s(1+n,q;y) - (1+n) Sigma(y),  (2) 자료의 지수 Ev(a_n) + n v(a_n) = Gam_n (v 는 cover_pl 의 직접 조건화 R(m)),  (3) R 의 기울기 0,  (4) 1RSB 의 x 에서 Ev = v, 곧 손실 = -v.
사용: full3.py 모형 d..."""
import os; os.environ.update({k: '1' for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')}); import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import resp, upper2, cover_pl, exist_sim; from resp import *; from rsb1 import MODS, Mod, M; from scipy.optimize import minimize; import time
import mpmath as mp
torch.set_num_threads(1); T0 = time.time(); nm, d = sys.argv[1], float(sys.argv[2]); 
co, Ec, q = MODS[nm]; m = Mod(co); Ec = M(Ec); r = m.coef(Ec, M(q)); f = {a: float(b) for a, b in m.co.items()}; q = float(r['q']); base_model = exist_sim.model; Y = [None]
def model2(co, E):
    c, k, A, y, mu = base_model(co, E); y = y if Y[0] is None else Y[0]; return c, k, A, y, (k*y).sum()
for a in (exist_sim, cover_pl, upper2, resp): a.model = model2
if nm == 'A':
    from conv import solve; t = exist_sim.start().numpy()
    for s in np.linspace(0, 1, 11): t = stat(f, 1.571+s*(float(Ec)-1.571), .5+s*(q-.5), torch.tensor(t))[0].numpy()
else: t = np.array(json.load(open(dict(B='modelB/start.json', C='general/m/k20_56_14/start.json', D='general/m/k12_55_12/start.json')[nm]))['t'])
z = [1-r['gE']/(r['g2']+r['w'])*d/10, r['q'], M(0), M(0)]; prev = None
for i in range(1, 11): z, S, _ = m.solve(Ec+M(d)*i/10, z)
E = Ec+M(d); yy = m.y0(E); yy = [yy[0]+z[2], yy[1]+z[3], yy[2]-z[2]-z[3]]; sg = lambda y: mp.log(m.B/m.A)/2+sum(k*a for k, a in zip(m.ks, y))**2/4/m.B-sum(a*a/2/m.co[k] for k, a in zip(m.ks, y)); rsb = float(m.sig(E)-S); dS = float(m.sig(E)-sg(yy)); y1 = np.array([float(a) for a in yy]); c, k, _, y0, _ = base_model(f, float(Ec))
for s in np.linspace(0, 1, 6): Y[0] = y0+s*(y1-y0); t = stat(f, float(E), q, torch.tensor(t))[0].numpy()
for _ in range(8):   # G(q) 의 정류점
    h = 1e-3; g = [stat(f, float(E), q+a, torch.tensor(t)) for a in (-h, 0, h)]; s = -(g[2][2]-g[0][2])/2/h*h*h/(g[2][2]-2*g[1][2]+g[0][2]); q += float(np.clip(s, -.01, .01)); t = stat(f, float(E), q, torch.tensor(t))[0].numpy()
    if abs(s) < 1e-7: break

x1, q1 = float(z[0]), float(z[1]); n1 = x1-1; L0 = rsb-dS
upper2.stat = lambda co, E, q, t0: (torch.as_tensor(t0), torch.zeros(()), torch.tensor(0.))
c_, k_, A1, y_, mu = model2(f, float(E)); cT, kT, yT = torch.tensor(c_), torch.tensor(k_.astype(float)), torch.tensor(y_); K = 3; ld2 = lambda M_: torch.log(torch.abs(M_[0, 0]*M_[1, 1]-M_[0, 1]*M_[1, 0]))
def parts(T, q):
    l = T[:K]; r0, s0, rh, sg, tau = T[K:]; one = torch.ones(()); al = (cT*(l*kT*q**(kT-1)+kT*(kT-1)*q**(kT-2)*tau)).sum(); be = (cT*kT*q**(kT-1)).sum()
    Kx = lambda x, p1, p2, z: (cT*(l**2*x**kT+l*kT*x**(kT-1)*(p1+p2)+kT*(kT-1)*x**(kT-2)*p1*p2+kT*x**(kT-1)*z)).sum()-(al**2*(x-q*q)+al*be*(p1+p2-2*q*tau)+be**2*(z-tau**2))/A1   # D0 조건부
    X = torch.stack([torch.stack([torch.tensor(q), rh]), torch.stack([rh, sg])]); S = torch.stack([torch.stack([one, r0]), torch.stack([r0, s0])]); h = torch.stack([torch.tensor(q), tau]); C = X-torch.outer(h, h); w = l*q**kT+kT*q**(kT-1)*tau
    return X, S, S-X, C, Kx(X[0, 0], rh, rh, sg), Kx(one, r0, r0, s0), (cT*w**2).sum(), (yT*w).sum()
def Gn(T, q, n):   # Gam_n / n
    X, S, D, C, KX, KS, kap0, l0 = parts(T, q); B = D+n*C; e = .5*np.log(A1)+(yT**2/2/cT).sum()-(T[:K]*yT).sum()+.5
    return l0+.5*ld2(D)+.5*(KS-KX)-mu*T[K]+e+(.5*(ld2(B)-ld2(D))/n)+n/2*(KX-kap0)
def solveT(T, q, n):
    for _ in range(60):
        g = grad(Gn)(T, q, n); H = hessian(Gn)(T, q, n); a, U = torch.linalg.eigh(H); D_ = torch.sqrt(torch.abs(torch.diag(H)))+1e-12; Hs = H/torch.outer(D_, D_); U, S_, V = torch.linalg.svd(Hs); inv = torch.where(S_ > 1e-11*S_[0], 1/S_, 0.); st = (V.T@(inv*(U.T@(g/D_))))/D_; T = T-st
        if float((st*D_).abs().max()) < 1e-13: break
    return T, float((g/D_).abs().max())
if __name__ == '__main__':
    T = torch.tensor(t[:K+5]); qs0 = q
    for s_ in np.linspace(0, 1, 9)[1:]: T, gr = solveT(T, qs0+s_*(q1-qs0), n1*s_)
    G_ = n1*float(Gn(T, q1, n1)); rep = float(m.s(M(1)+z[0]-1, z[1], [M(a) for a in y1])-z[0]*sg([M(a) for a in y1])); print('%s d %g x %.8f q %.6f | 잔차 %.1e | (1) Gam_n %.10e, 복제 %.10e, 차 %.1e' % (nm, d, x1, q1, gr, G_, rep, G_-rep), flush=True)
    X, S, D, C, KX, KS, kap0, l0 = parts(T, q1); Kp = torch.linalg.inv(D+n1*C)@C@torch.linalg.inv(D); ln = float(l0+(Kp*D).sum()+n1*(KX-kap0)); tn = np.r_[T.numpy(), q1]
    _, o = run(f, float(E), q1, tn, True); ep = o['S 고정']['ep']; C = C.numpy(); a = np.sqrt(C[0, 0]); b = C[0, 1]/a; p = torch.tensor([np.log(a), b, .5*np.log(C[1, 1]-b*b), ln, float(D[0, 0]), float(D[0, 1]), float(D[1, 1])]); Ev = float(ep(p)); gE = grad(ep)(p)
    resp.val.l1 = ln; P = resp.val(f, float(E), q1, tn, np.zeros(3), 0., full=True); x0 = np.r_[q1, P.m[1:3]]; v = P.R(x0[None])[0]; h = 1e-4; gR = np.array([P.R((x0+h*a)[None])[0]-P.R((x0-h*a)[None])[0] for a in np.eye(3)])/2/h; hR = np.array([[(P.R((x0+h*(a+b))[None])[0]-P.R((x0+h*(a-b))[None])[0]-P.R((x0-h*(a-b))[None])[0]+P.R((x0-h*(a+b))[None])[0])/4/h/h for a in np.eye(3)] for b in np.eye(3)])
    print('   G 방향의 정류 %.1e | (2) Ev %.10e, v = R(m) %.10e, Ev + n v - Gam_n = %.1e | (3) grad R(m) %.1e, 헤시안 최대 %.2e | (4) -Ev 와 1RSB 손실 %.10e 의 상대차 %.1e, -v 의 상대차 %.1e' % (float(gE[4:].abs().max()), Ev, v, Ev+n1*v-G_, abs(gR).max(), np.linalg.eigvalsh(hR)[-1], L0, -Ev/L0-1, -v/L0-1), flush=True)
    if os.environ.get('SCAN'):   # 다른 겹침: sup_z R(q',z) < v 이어야 한다 (격자 탐색, 인증 아님). q' ~ 0 은 쌍으로 따로 본다
        qs = np.round(np.arange(-.96, .97, .04), 4); qs = np.r_[qs[abs(qs) > .03], q1+np.array([-.06, -.03, -.015, .015, .03, .06])]; qs = qs[abs(qs) < .985]; V = np.array([P.sup(x)[0] for x in qs]); bad = qs[V > v]; j = V.argmax()
        print("   (5) 다른 q': 최대 R %.3e @%.3f (기준 v %.3e) | R > v 인 q': %s" % (V[j], qs[j], v, np.round(np.sort(bad), 3)), flush=True)
