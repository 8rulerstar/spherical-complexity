"""S(E) = 0 인 에너지와 바닥상태 에너지(영온도 Crisanti-Sommers, 1RSB 시험함수의 최소)의 대조. 둘은 다른 식이다."""
import sys; from rsb1 import *; from scipy.optimize import minimize; import numpy as np
for nm in sys.argv[1]:
    co, Ec, q = MODS[nm]; m = Mod(co); Ec = M(Ec); r = m.coef(Ec, M(q)); n1 = -r['gE']/(r['g2']+r['w']); d = M('1e-3'); z = [1+n1*d, r['q'], M(0), M(0)]; z, S, H = m.solve(Ec+d, z); st = M('1e-3') if nm == 'A' else M('5e-3'); D = [d]; Z = [z]; Ss = [S]; edge = None
    def mu2(E, z): y = m.y0(E); return sum(k*a for k, a in zip(m.ks, [y[0]+z[2], y[1]+z[3], y[2]-z[2]-z[3]]))**2/4/m.B
    while S > 0 and len(D) < 60:
        dn = d+st; g = z if len(Z) < 2 else [a+(a-b)*(dn-d)/(d-D[-2]) for a, b in zip(z, Z[-2])]
        try: z2, S2, H = m.solve(Ec+dn, g); assert 0 < z2[0] < 1 and 0 < z2[1] < 1
        except Exception: st /= 2; assert st > 1e-7; continue
        if edge is None and mu2(Ec+dn, z2) > 1: edge = Ec+dn
        z, S, d = z2, S2, dn; D.append(d); Z.append(z); Ss.append(S)
    a, b = D[-2], D[-1]; sa, sb = Ss[-2], Ss[-1]; za = Z[-2]
    for _ in range(8):
        c = b-sb*(b-a)/(sb-sa); z, S, H = m.solve(Ec+c, z); a, sa, b, sb = b, sb, c, S
        if abs(S) < 1e-16: break
    c2 = {k: float(v) for k, v in m.co.items()}; X, A = float(m.x0), float(m.A); f = lambda p: .5*(np.exp(p[0])*X+np.exp(p[1])*A+np.exp(-p[0])*np.log1p(np.exp(p[0]-p[1]))); g = min((minimize(f, s, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-15, maxiter=5000)) for s in ([0, 0], [-1, -1], [1, -1])), key=lambda r: r.fun)
    print(nm, 'S = 0 인 E', mp.nstr(Ec+c, 11), '| 1RSB 바닥상태', '%.10f' % g.fun, '| 그때 x %s q %s mu^2/4B %s' % (mp.nstr(z[0], 6), mp.nstr(z[1], 6), mp.nstr(mu2(Ec+c, z), 7)), '| 벌크 끝을 처음 넘는 격자 E', mp.nstr(edge, 7) if edge else '없음', flush=True)
