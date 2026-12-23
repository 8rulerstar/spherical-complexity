"""Replica quantities for a general mixture (not rigorous). Mix.dtyp(q,E,mu) is D(q;E) of Section 7, Mix.d2 the two-point rate with energy and radial derivative fixed."""
import sys, os
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
mp.mp.dps = 40; M = mp.mpf
def om(t):
    t = abs(t); return t*t/4-M(1)/2 if t <= 2 else t*t/4-M(1)/2-t*mp.sqrt(t*t-4)/4+mp.log((t+mp.sqrt(t*t-4))/2)
class Mix:
    def __init__(s, co): s.co = {int(k): M(v) for k, v in co.items()}; s.x0, s.x1, s.x2 = s.d(1)
    def d(s, q):
        q = M(q); return (sum(a*q**k for k, a in s.co.items()), sum(a*k*q**(k-1) for k, a in s.co.items()), sum(a*k*(k-1)*q**(k-2) for k, a in s.co.items()))
    def one(s, E, mu):               # (Sigma(E,mu), beta, rho_d)
        A = mp.matrix([[s.x0, s.x1], [s.x1, s.x1+s.x2]]); l = mp.lu_solve(A, mp.matrix([E, mu]))
        return mp.log(s.x2/s.x1)/2+M(1)/2+om(mu/mp.sqrt(s.x2))-(l[0]*E+l[1]*mu)/2, l[0], l[1]
    def mu(s, E):
        f = lambda m: s.one(E, m)[0]; a, b = M(0), 4*mp.sqrt(s.x2)+4*E*s.x1/s.x0
        n = 80; i = max(range(n+1), key=lambda i: f(a+(b-a)*i/n)); l, u = a+(b-a)*max(i-1, 0)/n, a+(b-a)*min(i+1, n)/n
        return golden(f, l, u)[0]
    def F(s, x, q, E, mu, be, d, r):
        X0, X1, X2 = s.d(q); y = x-1; Pd = d+y*r*q; Po = d*q+r+(x-2)*r*q; Wd = Pd*d+y*Po*r; Wo = Pd*r+Po*d+(x-2)*Po*r
        return x*((be*be*(s.x0+y*X0)+2*be*(s.x1*Pd+y*X1*Po)+s.x1*Wd+y*X1*Wo+s.x2*Pd*Pd+y*X2*Po*Po)/2-be*E-mu*Pd)
    def dtyp(s, q, E, mu, o=None):
        q = M(q); S, be, d = o or s.one(E, mu); X1 = s.d(q)[1]; h = M(10)**-12
        g = lambda r: (s.F(1+h, q, E, mu, be, d, r)-s.F(1-h, q, E, mu, be, d, r))/(2*h)
        a, b, c = g(M(-1)), g(M(0)), g(M(1)); A, B = (a+c)/2-b, (c-a)/2; assert A > 0
        T = mp.log(1-q)+q-mp.log(s.x1-X1)-X1/s.x1
        return (T+mp.log(s.x2)+1)/2+om(mu/mp.sqrt(s.x2))+b-B*B/(4*A)-S
    def d2(s, q, E, mu):
        q = M(q); X1 = s.d(q)[1]; f = lambda v: s.F(M(2), q, E, mu, *v); n = 3; e = [mp.matrix([int(i == j) for j in range(3)]) for i in range(3)]; z = mp.matrix([0, 0, 0]); f0 = f(z)
        H = mp.matrix(3, 3); G = mp.matrix(3, 1)
        for i in range(3):
            G[i] = (f(e[i])-f(-e[i]))/2
            for j in range(3): H[i, j] = (f(e[i]+e[j])-f(e[i]-e[j])-f(e[j]-e[i])+f(-e[i]-e[j]))/4
        v = mp.lu_solve(H, G); return (mp.log(1-q*q)-mp.log(s.x1**2-X1**2))/2+mp.log(s.x2)+1+2*om(mu/mp.sqrt(s.x2))-(G.T*v)[0]/2-2*s.one(E, mu)[0]
def golden(f, l, u, n=90):
    g = (mp.sqrt(5)-1)/2; a, b = u-g*(u-l), l+g*(u-l); fa, fb = f(a), f(b)
    for _ in range(n):
        if fa > fb: u, b, fb = b, a, fa; a = u-g*(u-l); fa = f(a)
        else: l, a, fa = a, b, fb; b = l+g*(u-l); fb = f(b)
    return (l+u)/2, f((l+u)/2)
