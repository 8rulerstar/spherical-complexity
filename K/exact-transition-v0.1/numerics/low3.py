"""E = E_c + d 의 하한 시험. y 는 1RSB 의 차수별 배분, 고정점 자료 (C,l) 는 국소 이웃 지수의 최댓값이 0 이 되도록 sigma^2 방향으로 기울인다 (정확히는 -(자료의 몫). E[N_t^2] <= (E N_t)^2 e^{o(N)} 에 필요한 값).
 잃는 지수 loss = [Sigma(E) - Sigma(y)] - E(C,l), 이것을 c d^2 및 1RSB 의 Sigma - S 와 비교. 그 자료 아래에서 sup_z R(q', z) <= -(자료의 몫) 을 모든 q' 에서 본다.
사용: low3.py 모형 d [q' 간격]"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import resp, upper2, cover_pl, exist_sim; from resp import *; from rsb1 import MODS, Mod, M; from scipy.optimize import minimize; import time
import mpmath as mp
T0 = time.time(); nm, d = sys.argv[1], float(sys.argv[2]); st = float(sys.argv[3]) if len(sys.argv) > 3 else .02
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
res, out = run(f, float(E), q, t); o = out['S 고정']; K = 3; r0, s0, rh, sgm, tau, rr = t[K:]; resp.val.l1 = float(o['p0'][3]); Dp = o['dp']/o['s2p']; X_ = o['toX'](o['p0'])
def local(P):
    b = P.m[:3].copy(); b[0] = q; x, h = b, 1e-2; v = P.R(x[None])[0]; dirs = np.array([p for p in np.ndindex(3, 3, 3)])-1.
    while h > 1e-7:
        Q = x+h*dirs; w = P.R(Q); j = w.argmax()
        if w[j] > v+1e-17: x, v = Q[j], w[j]
        else: h /= 3
    return v, x
mk = lambda s: resp.val(f, float(E), q, t, (o['toX'](o['p0']+s*Dp)-X_).numpy(), float(s*Dp[3]), full=True)
def costf(b):
    w = o['p0']+b*Dp; fe = lambda G: o['ep'](torch.cat([w[:4], G])); G_ = w[4:]
    for _ in range(6): G_ = G_-torch.linalg.solve(hessian(fe)(G_), grad(fe)(G_))
    return -float(fe(G_))
tgt = lambda b: local(mk(b))[0]+costf(b)   # 2차 모멘트의 조건: 국소 최대 = -(자료의 몫)
G1 = local(mk(0.))[0]; a, va = 0., G1; b = -G1; vb = tgt(b)
for _ in range(6):
    if abs(vb) < 1e-14: break
    b2 = b-vb*(b-a)/(vb-va); a, va, b = b, vb, b2; vb = tgt(b)
P = mk(b); lv, lx = local(P); cost = costf(b); cc = float(r['c']); print('%s d %g q %.6f | G %.3e 기울인 뒤 국소 최대 %.1e | 배분의 몫 %.4e 자료의 몫 %.4e | loss/d^2 %.6f 1RSB/d^2 %.6f c %.6f | loss/1RSB - 1 %.2e' % (nm, d, q, G1, lv, dS, cost, (dS+cost)/d**2, rsb/d**2, cc, (dS+cost)/rsb-1), flush=True)
print('  cost/(b^2/2 sig2) - 1 = %.2e, b/-G - 1 = %.2e, sig2 %.10f' % (cost/(b*b/2/o['s2p'])-1, b/-G1-1, o['s2p']), flush=True)
if len(sys.argv) > 4: sys.exit()
qs = np.round(np.arange(-.98, .985, st), 4); qs = qs[abs(qs) > 1e-9] if not os.environ.get('QR') else np.arange(*map(float, os.environ['QR'].split(','))); V = np.array([P.sup(x)[0] for x in qs]); far = abs(qs-q) > .06
i = np.where(far & (abs(qs) > .05))[0]; j = i[V[i].argmax()]; near = ~far; P0 = mk(0.); loc = [(x, P.sup(x)[0]) for x in q+np.array([-.03, -.01, -.003, .003, .01, .03])]
print('  먼 q\' 의 최대 %.3e @%.3f | q\' ~ 0: sup R/q\'^2 최대 %.3e | q* 근방 최대 %.2e | 전체에서 R > -(자료의 몫) 인 q\' (0 근방 제외): %s' % (V[j], qs[j], max(P.sup(x)[0]/x/x for x in (-.05, -.03, -.01, .01, .03, .05)), max(v for _, v in loc), qs[(V > -cost) & (abs(qs) > .05) & far].tolist()), flush=True)
print('  q* 근방 (q\'-q*, sup R):', ' '.join('%.3f:%.2e' % (x-q, v) for x, v in loc), '| q\' > .9:', ' '.join('%.2f:%.2e' % (x, v) for x, v in zip(qs, V) if x > .9), '| 원점의 값 %.1e' % P.R(np.zeros((1, 3)))[0], '| %.0fs' % (time.time()-T0))
