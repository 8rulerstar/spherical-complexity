"""Recomputes the numbers of the manuscript from its formula (1.2) for s(x,q;y) alone (high-precision floating point, not a certificate).
Independent of the programs in notes/. Usage: formula.py [A B C D E F]"""
import sys, mpmath as mp
mp.mp.dps = 40; M = mp.mpf
MODELS = {'A': ({2: '.6', 3: '.36', 8: '.04'}, 1.572285, .5368), 'B': ({2: '.5', 3: '.45', 12: '.05'}, 1.596338, .4544), 'C': ({2: '.3', 3: '.56', 20: '.14'}, 1.646318, .5097),
          'D': ({2: '.33', 3: '.55', 12: '.12'}, 1.698151, .5746), 'E': ({2: '.39', 3: '.55', 12: '.06'}, 1.643797, .626), 'F': ({2: '.39', 3: '.55', 16: '.06'}, 1.614474, .537)}
class Mixture:
    def __init__(self, c):
        self.c = {k: M(v) for k, v in c.items()}; self.k = list(self.c); f = lambda j: sum(v*mp.ff(k, j) for k, v in self.c.items())
        self.one, self.A, self.B = f(0), f(1), f(2); self.bh = 1/(self.one+self.A**2/(self.B-self.A)); self.dh = self.A*self.bh/(self.B-self.A); self.Eb = 1/self.dh/mp.sqrt(self.B)
    def d1(self, t): return sum(k*v*t**(k-1) for k, v in self.c.items())
    def d2(self, t): return sum(k*(k-1)*v*t**(k-2) for k, v in self.c.items())
    def ystar(self, E): return [self.c[k]*(self.bh+k*self.dh)*E for k in self.k]
    def Sigma(self, E): return mp.log(self.B/self.A)/2-self.bh*E*E/2
    def s(self, x, q, y):
        m = len(self.k); mu = sum(k*a for k, a in zip(self.k, y)); g = lambda t, a, b: self.d1(t)*a+self.d2(t)*b; C = mp.zeros(m+1)
        for i, k in enumerate(self.k):
            C[i, i] = x*self.c[k]*(1+(x-1)*q**k); C[i, m] = C[m, i] = x*k*self.c[k]*(q+q**(k-1)*(1+(x-2)*q))
        W = g(1, 1, q*q)+(x-2)*g(1, q, q*q)+g(q, q, 1)+(x-2)*(2*g(q, q, q)+g(q, 1, q*q))+(x-2)*(x-3)*g(q, q, q*q)
        C[m, m] = x*W/(x-1); v = mp.matrix([x*a for a in y]+[x*mu*q]); ld = lambda t: (x-1)*mp.log(1-t)+mp.log(1+(x-1)*t)
        return x*(mp.log(self.B/self.A)/2+mu**2/(4*self.B))+(ld(q)-ld(self.d1(q)/self.A))/2-(v.T*mp.lu_solve(C, v))[0]/2
def grad_hess(f, z, h):
    n = len(z); at = lambda *p: f([a+sum(w for j, w in p if j == i) for i, a in enumerate(z)]); g = mp.matrix([(at((i, h))-at((i, -h)))/2/h for i in range(n)]); H = mp.matrix(n, n)
    for i in range(n):
        for j in range(i+1): H[i, j] = H[j, i] = (at((i, h), (j, h))-at((i, h), (j, -h))-at((i, -h), (j, h))+at((i, -h), (j, -h)))/4/h/h
    return g, H
if __name__ == '__main__':
    for name in sys.argv[1:] or list(MODELS):
        c, Ec, q = MODELS[name]; X = Mixture(c); Ec, q = M(Ec), M(q); t = M(10)**-10
        slope = lambda q, y: (X.s(1+t, q, y)-X.s(1-t, q, y))/2/t   # d s/d x at x = 1
        G = lambda q, E: slope(q, X.ystar(E))-X.Sigma(E); h = M(10)**-8
        for _ in range(12):   # G = 0, dG/dq = 0
            gq = (G(q+h, Ec)-G(q-h, Ec))/2/h; q -= gq/((G(q+h, Ec)-2*G(q, Ec)+G(q-h, Ec))/h/h); GE = (G(q, Ec+h)-G(q, Ec-h))/2/h; Ec -= G(q, Ec)/GE
        y0 = X.ystar(Ec); mv = lambda e: [y0[0]+e[0], y0[1]+e[1], y0[2]-e[0]-e[1]]; u = M(10)**-6; Qv = (X.s(1+u, q, y0)-2*X.Sigma(Ec)+X.s(1-u, q, y0))/u/u
        Gy = mp.matrix([(slope(q, mv([h*(i == j) for j in range(2)]))-slope(q, mv([-h*(i == j) for j in range(2)])))/2/h for i in range(2)])
        Sy = lambda e: mp.log(X.B/X.A)/2+sum(k*a for k, a in zip(X.k, mv(e)))**2/(4*X.B)-sum(a*a/X.c[k] for k, a in zip(X.k, mv(e)))/2
        dS = mp.matrix([(slope(q, mv([h*(i == j) for j in range(2)]))-Sy([h*(i == j) for j in range(2)])-slope(q, mv([-h*(i == j) for j in range(2)]))+Sy([-h*(i == j) for j in range(2)]))/2/h for i in range(2)])
        H = -grad_hess(Sy, [M(0)]*2, M(10)**-8)[1]; w = (dS.T*mp.lu_solve(H, dS))[0]; c2 = GE**2/2/(Qv+w)
        print('%s E_c %s q %s E_b %s Sigma(E_c) %s G_E %s c %s' % (name, mp.nstr(Ec, 12), mp.nstr(q, 8), mp.nstr(X.Eb, 7), mp.nstr(X.Sigma(Ec), 6), mp.nstr(GE, 7), mp.nstr(c2, 7)), flush=True)
        z = [1-GE/(Qv+w)*M(10)**-4, q, M(0), M(0)]
        z0, d0 = z, M(10)**-4
        for d in ('1e-4', '3e-4', '1e-3', '2e-3', '4e-3', '7e-3', '1e-2'):   # one-step formula on the branch from E_c, start scaled from the last point
            f = M(d)/d0; z = [1+(z0[0]-1)*f, q+(z0[1]-q)*f, z0[2]*f, z0[3]*f]; E = Ec+M(d); yE = X.ystar(E); F = lambda z: X.s(z[0], z[1], [yE[0]+z[2], yE[1]+z[3], yE[2]-z[2]-z[3]])/z[0]
            try:
                for _ in range(25):
                    g, Hs = grad_hess(F, z, M(10)**-10); st = mp.lu_solve(Hs, g); z = [a-b for a, b in zip(z, st)]
                    if max(abs(a) for a in st) < M(10)**-16: break
                else: raise ValueError('no convergence')
                assert 0 < z[0] < 1-M(d)/100 and 0 < z[1] < 1, 'left the branch'; z0, d0 = z, M(d)
                print('   d %s x %s q %s Sigma-S %s /d^2 %s' % (d, mp.nstr(z[0], 6), mp.nstr(z[1], 6), mp.nstr(X.Sigma(E)-F(z), 7), mp.nstr((X.Sigma(E)-F(z))/M(d)**2, 6)), flush=True)
            except Exception as ex: print('   d %s stop: %s' % (d, str(ex)[:60])); break
