"""E_c 위의 전형 지수의 1RSB 예측 (복제 계산, 엄밀하지 않음): S(E) = max_y min_{x,q} s(x,q;y)/x.
s(x,q;y) = x개의 임계점(서로 겹침 q, 저마다 F_k = y_k, grad F = mu u)의 기대 지수. mu = sum k y_k, 벌크 안(mu^2 < 4 B).
 s = x (.5 log(B/A) + mu^2/(4B)) + .5 logdet Q - .5 logdet(xi'(Q)/A) - .5 v' C^-1 v.  사용: rsb1.py 모형(A|B|C|D)"""
import sys, mpmath as mp
mp.mp.dps = 50; M = mp.mpf
MODS = {'A': ({2: '.6', 3: '.36', 8: '.04'}, '1.572285214763', '.536833'), 'B': ({2: '.5', 3: '.45', 12: '.05'}, '1.596338388287', '.4544297'), 'C': ({2: '.3', 3: '.56', 20: '.14'}, '1.646318396905', '.5096'), 'D': ({2: '.33', 3: '.55', 12: '.12'}, '1.698150621581', '.575')}
class Mod:
    def __init__(s, co): s.co = {k: M(v) for k, v in co.items()}; s.ks = list(s.co); s.x0 = sum(s.co.values()); s.A = sum(k*c for k, c in s.co.items()); s.B = sum(k*(k-1)*c for k, c in s.co.items())
    def y0(s, E): b = E/(s.x0+s.A**2/(s.B-s.A)); d = b*s.A/(s.B-s.A); return [s.co[k]*(b+k*d) for k in s.ks]
    def sig(s, E): return mp.log(s.B/s.A)/2-E*E/2/(s.x0+s.A**2/(s.B-s.A))
    def form(s, x, q, y):   # v' C^-1 v, 관측량 sum_a F_k(u_a) 와 R = sum_{a != b} D_{u_b} F(u_a). R 은 (x-1) 로 나눔
        m = len(s.ks); C = mp.zeros(m+1); mu = sum(k*a for k, a in zip(s.ks, y)); h = lambda k, t: k*s.co[k]*t**(k-1); G = lambda t, bc, bycx: sum(k*c*t**(k-1)*bc+k*(k-1)*c*t**(k-2)*bycx for k, c in s.co.items()); o = M(1); v = mp.matrix([x*a for a in y]+[x*q*mu])
        for i, k in enumerate(s.ks): C[i, i] = x*s.co[k]*(1+(x-1)*q**k); C[i, m] = C[m, i] = x*(h(k, o)*q+h(k, q)*(1+(x-2)*q))
        W = G(o, o, q*q)+(x-2)*G(o, q, q*q)+G(q, q, 1)+(x-2)*(G(q, q, q)+G(q, o, q*q)+G(q, q, q))+(x-2)*(x-3)*G(q, q, q*q); C[m, m] = x*W/(x-1)
        return (v.T*mp.lu_solve(C, v))[0]
    def s(s, x, q, y):
        mu = sum(k*a for k, a in zip(s.ks, y)); p = sum(k*c*q**(k-1) for k, c in s.co.items())/s.A; ld = lambda t: (x-1)*mp.log(1-t)+mp.log(1+(x-1)*t); return x*(mp.log(s.B/s.A)/2+mu**2/4/s.B)+(ld(q)-ld(p))/2-s.form(x, q, y)/2
    def F(s, x, q, e, E):   # e: y 의 이동 (앞 두 자리는 자유, 셋째는 합 = E 로 정함)
        y = s.y0(E); return s.s(x, q, [y[0]+e[0], y[1]+e[1], y[2]-e[0]-e[1]])/x
    def solve(s, E, z):   # z = (x, q, e0, e1): 정류점의 뉴턴
        h = M(10)**-10; f = lambda z: s.F(z[0], z[1], z[2:], E)
        for it in range(30):
            I = [[h*(i == j) for j in range(4)] for i in range(4)]; ad = lambda *a: [sum(t) for t in zip(z, *a)]; ng = lambda a: [-t for t in a]; f0 = f(z); g = mp.matrix([(f(ad(I[i]))-f(ad(ng(I[i]))))/2/h for i in range(4)]); H = mp.matrix(4, 4)
            for i in range(4):
                for j in range(i+1): H[i, j] = H[j, i] = (f(ad(I[i], I[j]))-f(ad(I[i], ng(I[j])))-f(ad(ng(I[i]), I[j]))+f(ad(ng(I[i]), ng(I[j]))))/4/h/h
            st = mp.lu_solve(H, g); z = [a-b for a, b in zip(z, st)]
            if max(abs(t) for t in st) < M(10)**-20: break
        else: raise ValueError
        return z, f(z), H
    def coef(s, Ec, q):   # c = G_E^2 / (2 (g2 + G_y H^-1 G_y)), 모두 x = 1 에서
        h = M(10)**-9; G = lambda q, e, E: (s.F(1+h, q, e, E)-s.F(1-h, q, e, E))/2/h; k = M(10)**-7; z = [M(0)]*2
        for _ in range(20):
            a, b, c = G(q-k, z, Ec), G(q, z, Ec), G(q+k, z, Ec); st = (c-a)/2/k/((c-2*b+a)/k/k); q -= st
            if abs(st) < 1e-18: break
        gE = (G(q, z, Ec+k)-G(q, z, Ec-k))/2/k; F0 = lambda n: s.F(1+n, q, z, Ec); t = M(10)**-6; g2 = (F0(t)-2*s.sig(Ec)+F0(-t))/t/t; e = lambda i, d: [d if j == i else M(0) for j in range(2)]; gy = mp.matrix([(G(q, e(i, k), Ec)-G(q, e(i, -k), Ec))/2/k for i in range(2)]); H1 = mp.matrix([[1/s.co[s.ks[i]]*(i == j)+1/s.co[s.ks[2]]-M((s.ks[i]-s.ks[2])*(s.ks[j]-s.ks[2]))/2/s.B for j in range(2)] for i in range(2)]); w = (gy.T*mp.lu_solve(H1, gy))[0]
        return dict(q=q, G=G(q, z, Ec), gE=gE, g2=g2, w=w, c=gE**2/2/(g2+w))
if __name__ == '__main__':
    for nm in sys.argv[1]:
        co, Ec, q = MODS[nm]; m = Mod(co); Ec = M(Ec); r = m.coef(Ec, M(q)); print(nm, 'E_c', mp.nstr(Ec, 13), ' '.join('%s %s' % (k, mp.nstr(v, 9)) for k, v in r.items()), flush=True)
        n1 = -r['gE']/(r['g2']+r['w']); z = None; D0 = None
        for d in ('1e-6', '1e-5', '1e-4', '3e-4', '1e-3', '2e-3', '4e-3', '6e-3', '7e-3', '1e-2', '2e-2'):
            d = M(d); E = Ec+d; g = [1+n1*d, r['q'], M(0), M(0)] if z is None else [1+(z[0]-1)*d/D0, z[1], z[2]*d/D0, z[3]*d/D0]
            try: z, S, H = m.solve(E, g)
            except Exception as ex: print('  멈춤', mp.nstr(d, 3), repr(ex)[:60]); break
            D0 = d; y = m.y0(E); y = [y[0]+z[2], y[1]+z[3], y[2]-z[2]-z[3]]; mu = sum(k*a for k, a in zip(m.ks, y)); print('  d %s x %s q %s | Sigma %s S %s 차 %s 차/d^2 %s | mu^2/4B %s' % (mp.nstr(d, 3), mp.nstr(z[0], 7), mp.nstr(z[1], 7), mp.nstr(m.sig(E), 7), mp.nstr(S, 7), mp.nstr(m.sig(E)-S, 7), mp.nstr((m.sig(E)-S)/d**2, 8), mp.nstr(mu**2/4/m.B, 5)), flush=True)
