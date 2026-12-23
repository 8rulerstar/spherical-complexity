"""VAR_ID.md 의 검산. (1) 닫힌 식 Q = K(X) - kap0 - .5 tr((D^-1 C)^2) 와 s''(1), sigma^2. (2) Gam_n 의 정류값 + (1+n) Sigma = s(1+n,q;y) (n 은 정수가 아님, 임의의 q). (3) 2x2 범함수 Om(a;C,P,G) 의 정류값이 E 의 르장드르 변환과 같은 이차 계수를 주는지, 1차 응답이 P = G 와 (R) 을 만족하는지."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from upper2 import *; from rsb1 import MODS, Mod, M
nm = sys.argv[1]; co, Ec, q0 = MODS[nm]; f = {a: float(b) for a, b in co.items()}; m = Mod(co); rr = m.coef(M(Ec), M(q0))
if nm == 'A':
    from exist_sim import start; t = start().numpy()
    for s in np.linspace(0, 1, 11): t = stat(f, 1.571+s*(float(Ec)-1.571), .5+s*(float(rr['q'])-.5), torch.tensor(t))[0].numpy()
else: t = json.load(open(dict(B='modelB/start.json', C='general/m/k20_56_14/start.json', D='general/m/k12_55_12/start.json')[nm]))['t']
E, q = float(Ec), float(rr['q']); t, res, G0 = stat(f, E, q, torch.tensor(t)); _, out = run(f, E, q, t.numpy()); c0, k0, A1, y0, mu = model(f, E); c, k, y = torch.tensor(c0), torch.tensor(k0.astype(float)), torch.tensor(y0); K = 3
def parts(l, tau, q):
    al = (c*(l*k*q**(k-1)+k*(k-1)*q**(k-2)*tau)).sum(); be = (c*k*q**(k-1)).sum(); kap0 = (c*(l*q**k+k*q**(k-1)*tau)**2).sum()
    def KK(X):   # X: 2x2 (대칭이 아니어도 됨)
        x, p1, p2, z = X[0, 0], X[0, 1], X[1, 0], X[1, 1]; return (c*(l**2*x**k+l*k*x**(k-1)*(p1+p2)+k*(k-1)*x**(k-2)*p1*p2+k*x**(k-1)*z)).sum()-(al**2*(x-q*q)+al*be*(p1+p2-2*q*tau)+be**2*(z-tau**2))/A1
    return KK, kap0
mat = lambda a, b, d: torch.stack([torch.stack([a, b]), torch.stack([b, d])])
def Gam(n, p, q):   # p = (l, rho0, sig0, rho, sig, tau), r = q
    l, (r0, s0, rh, sg, tau) = p[:K], p[K:]; r = torch.tensor(q); one = torch.ones(()); KK, kap0 = parts(l, tau, q); X, S = mat(r, rh, sg), mat(one, r0, s0); D = S-X; h = torch.stack([r*0+q, tau]); C = X-torch.outer(h, h)
    return n*(.5*torch.log(-A1*torch.det(D))+.5+.5*(KK(S)-KK(X))+(y*(l*q**k+k*q**(k-1)*tau)).sum()-(l*y).sum()-mu*r0+(y**2/2/c).sum())+.5*torch.log(torch.det(torch.eye(2)+n*torch.linalg.solve(D, C)))+n*n/2*(KK(X)-kap0)
l, (r0, s0, rh, sg, tau, r) = t[:K], t[K:]; KK, kap0 = parts(l, tau, q); one = torch.ones(()); X, S = mat(r, rh, sg), mat(one, r0, s0); D = S-X; h = torch.tensor([q, float(tau)]); C = X-torch.outer(h, h); Di = torch.linalg.inv(D)
Q = float(KK(X)-kap0-.5*torch.trace(Di@C@Di@C)); s2 = float(rr['g2']+2*rr['G']); print(nm, "(1) Q %.12f s''(1) %.12f sigma^2 %.12f | 상대차 %.1e %.1e | r-q %.1e" % (Q, s2, out['S 소거']['s2p'], Q/s2-1, out['S 소거']['s2p']/Q-1, float(r)-q), flush=True)
yM = m.y0(M(Ec)); yM = [M(float(a)) for a in yM]; Sy = m.s(1+M(10)**-30, M('.3'), yM)
for q1 in (q, q-.02):
    line = []
    for n in (-.02, -.1, .05):
        p = t[:K+5].clone(); path = [(n*s, q+(q1-q)*s) for s in np.linspace(.1, 1, 10)]
        for nn, qq in path:
            for _ in range(12):
                g = jacrev(lambda z: Gam(nn, z, qq)/nn)(p); st = torch.linalg.lstsq(hessian(lambda z: Gam(nn, z, qq)/nn)(p), g[:, None], driver='gelsd', rcond=1e-11).solution[:, 0]; p = p-st
                if st.abs().max() < 1e-12: break
        line.append('n %+.2f 차 %.1e (Gam %.3e, 기울기 %.0e)' % (n, float(Gam(n, p, q1))+float((1+n)*Sy)-float(m.s(M(1+n), M(q1), yM)), float(Gam(n, p, q1)), float(g.abs().max())))
    print('  (2) q %.4f:' % q1, '; '.join(line), flush=True)
# (3)
pw = lambda x, e, co_: torch.stack([co_[i]*(x**int(e[i]) if e[i] > 0 else torch.ones(())) if float(co_[i]) != 0 else torch.zeros(()) for i in range(K)])   # 계수가 0 인 항은 거듭제곱을 만들지 않는다
al = (c*(l*k*q**(k-1)+k*(k-1)*q**(k-2)*tau)).sum(); be = (c*k*q**(k-1)).sum(); W = mat(al*al, al*be, be*be)/A1; ki = [int(v) for v in k0]
def G_(X):
    x, p1, p2, zz = X[0, 0], X[0, 1], X[1, 0], X[1, 1]; e1, e2, e3 = [[v-j for v in ki] for j in (1, 2, 3)]; a1 = pw(x, e1, c*k); a2 = pw(x, e2, c*k*(k-1)); a3 = pw(x, e3, c*k*(k-1)*(k-2))
    k11 = (l*l*a1).sum()+(l*a2).sum()*(p1+p2)+a3.sum()*p1*p2+a2.sum()*zz; return torch.stack([torch.stack([k11, (l*a1).sum()+a2.sum()*p2]), torch.stack([(l*a1).sum()+a2.sum()*p1, a1.sum()])])-W
def Sig(X, Y):   # K''(X)[Y]
    x, p1, p2, zz = X[0, 0], X[0, 1], X[1, 0], X[1, 1]; a2, a3 = pw(x, [v-2 for v in ki], c*k*(k-1)), pw(x, [v-3 for v in ki], c*k*(k-1)*(k-2)); a4 = pw(x, [v-4 for v in ki], c*k*(k-1)*(k-2)*(k-3)); b11 = (l*l*a2+l*a3*(p1+p2)+a4*p1*p2+a3*zz).sum(); la, s2_, s3 = (l*a2).sum(), a2.sum(), a3.sum()
    o11 = b11*Y[0, 0]+(la+s3*p2)*Y[0, 1]+(la+s3*p1)*Y[1, 0]+s2_*Y[1, 1]; return torch.stack([torch.stack([o11, (la+s3*p2)*Y[0, 0]+s2_*Y[1, 0]]), torch.stack([(la+s3*p1)*Y[0, 0]+s2_*Y[0, 1], s2_*Y[0, 0]])])
print('  K\', K\'\' 의 식과 자동미분의 차 %.1e %.1e' % (float((G_(X)-jacrev(KK)(X)).abs().max()), float(((KK(X+1e-4*D)+KK(X-1e-4*D)-2*KK(X))/1e-8-(D*Sig(X, D)).sum()).abs())))
det2 = lambda Y: Y[0, 0]*Y[1, 1]-Y[0, 1]*Y[1, 0]
inv2 = lambda Y: torch.stack([torch.stack([Y[1, 1], -Y[0, 1]]), torch.stack([-Y[1, 0], Y[0, 0]])])/det2(Y)
def KP(X):   # KK 를 정수 거듭제곱으로
    x, p1, p2, zz = X[0, 0], X[0, 1], X[1, 0], X[1, 1]; e = lambda j, co_: pw(x, [v-j for v in ki], co_).sum()
    return e(0, c*l*l)+e(1, c*l*k)*(p1+p2)+e(2, c*k*(k-1))*p1*p2+e(1, c*k)*zz-(W[0, 0]*(x-q*q)+W[0, 1]*(p1+p2-2*q*tau)+W[1, 1]*(zz-tau**2))
def Phi(x):
    X = mat(*x); De = S-X; return .5*torch.log(torch.abs(det2(De)))+.5*(KP(S)-KP(X)-(G_(X)*De).sum())-mu*r0
def Om(a, z):   # z = (r, rho, sig, P11, P12, P21, P22, G11, G12, G22)
    x = z[:3]; X = mat(*x); C = X-torch.outer(h, h); P = z[3:7].reshape(2, 2); G = mat(*z[7:]); g = grad(Phi)(x); A = mat(2*g[0], g[1], 2*g[2]); Kp = G_(X); Ci = inv2(C)
    return a*Phi(x)+a*a/2*(KP(X)-kap0)+.5*torch.log(det2(C))-.5*torch.log(det2(Kp))+.5*torch.trace(Kp@P@Ci@P.T)+.5*(P*Sig(X, P.T)).sum()+((A+a*Kp)*P).sum()-torch.log(torch.abs(det2(G)))-(A*G).sum()-.5*(G*Sig(X, G)).sum()-1
for nm_, fn in (('Phi', lambda x: Phi(x)), ('gradPhi', lambda x: grad(Phi)(x).sum()), ('K', lambda x: KP(mat(*x))), ('K1', lambda x: G_(mat(*x)).sum()), ('S', lambda x: Sig(mat(*x), D).sum())):
    if not torch.isfinite(hessian(fn)(torch.stack([r, rh, sg]))).all(): print('  NaN:', nm_)
z0 = torch.cat([torch.stack([r, rh, sg]), D.reshape(4), torch.stack([D[0, 0], D[0, 1], D[1, 1]])]); g0 = grad(lambda z: Om(0., z))(z0); H = hessian(lambda z: Om(0., z))(z0); a0 = torch.zeros(()); mix = jacrev(lambda a: grad(lambda z: Om(a, z))(z0))(a0); dz = -torch.linalg.solve(H, mix); val = float(hessian(lambda a: Om(a, z0))(a0)+mix@dz)
dC = mat(*dz[:3]); p = dz[3:7].reshape(2, 2); g = mat(*dz[7:]); J = D@Sig(X, dC)@D-dC+C@Di@p+p.T@Di@C
print("  (3) Om(0) %.1e 기울기 %.1e | Om 의 정류값의 2계 도함수 %.12f 상대차 %.1e | 응답: P-G 상대 %.1e, P 의 반대칭 %.1e, J + C D^-1 C 상대 %.1e | 헤시안 조건수 %.0e" % (float(Om(0., z0)), float(g0.abs().max()), val, val/Q-1, float((p-g).abs().max()/p.abs().max()), float((p[0, 1]-p[1, 0]).abs()/p.abs().max()), float((J+C@Di@C).abs().max()/(C@Di@C).abs().max()), float(torch.linalg.cond(H))), flush=True)
