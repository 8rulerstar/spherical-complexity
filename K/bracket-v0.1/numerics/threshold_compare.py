"""E_F - E_c for seven mixtures (Section 7, "From above"), 30 digits."""
from cluster_test import Mix, M, mp, golden
from general_scan import job as fjob
from multiprocessing import Pool
def go(co):
    mp.mp.dps = 30; s = {k: M(v) for k, v in co.items()}; X = Mix(s); a, x2, x0 = X.x1, X.x2, X.x0; bh = 1/(x0+a*a/(x2-a)); dh = bh*a/(x2-a)
    B, Eb, El = fjob({k: float(v) for k, v in co.items()}); b, q, q0 = map(M, B[1:])
    def EF(b, q, q0):
        r = 1-q*q; w = X.d(q)[1]**2*r/a; z = lambda t: X.d(q*q+r*t)[0]-w*t; f = lambda t: b*b*(r*X.d(q*q+r*t)[1]-w)-t/(1-t)**2; q0 = mp.findroot(f, q0)
        P = (b*b*(z(1)-z(q0))+q0/(1-q0)+mp.log(1-q0))/2; return (b*b*x0/2-mp.log(r)/2-P)/(b*(bh*X.d(q)[0]+dh*q*X.d(q)[1])), q0
    h = M(10)**-9; F = lambda b, q: EF(b, q, q0)[0]
    g = lambda b, q: ((F(b+h, q)-F(b-h, q))/(2*h), (F(b, q+h)-F(b, q-h))/(2*h))
    sol = mp.findroot(lambda b, q: g(b, q), (b, q), tol=1e-16, verify=False); b, q = sol; ef, q0 = EF(b, q, q0)

    def Eq(q):
        x = X.d(q); L = mp.log(1-q)+q-mp.log(1-x[1]/a)-x[1]/a; m = bh*a+(a+x2)*dh; K = X.dtyp(q, M(1), m)-L/2; return mp.sqrt(-L/(2*K)) if K > 0 else M(9)
    G = [M(i)/200 for i in range(4, 199)]; i = min(range(1, len(G)-1), key=lambda i: Eq(G[i])); qd, e = golden(lambda q: -Eq(q), G[i-1], G[i+1], 70)
    return co, ef, b, q, q0, -e, qd, bh*ef, dh*ef, El
if __name__ == '__main__':
    J = [{2: '.3', 3: '.56', 20: '.14'}, {2: '.3', 3: '.35', 20: '.35'}, {2: '.4', 3: '.48', 20: '.12'}, {2: '.5', 3: '.45', 20: '.05'}, {2: '.3', 3: '.35', 40: '.35'}, {2: '.3', 4: '.63', 20: '.07'}, {2: '.5', 3: '.4', 8: '.1'}]
    f = lambda v: mp.nstr(v, 9)
    with Pool() as P:
        for co, ef, b, q, q0, ed, qd, be, d, El in P.imap(go, J, 1): print(co, 'E_F', f(ef), 'E_d', f(ed), 'E_F-E_d', mp.nstr(ef-ed, 3), '| b', f(b), 'q', f(q), 'q0', f(q0), 'R=q^2+(1-q^2)q0', f(q*q+(1-q*q)*q0), '| q_d', f(qd), 'beta', f(be), 'd', f(d), flush=True)
