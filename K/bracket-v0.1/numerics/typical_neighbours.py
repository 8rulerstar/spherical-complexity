"""Replica symmetric computation of the typical number of neighbours at overlap q of a dominant critical point (Section 7, "From below"; not rigorous).
T(q,r) = d/dn at n=0 of the rate of E[N_u N_v^n], minus Sigma; r is the overlap between neighbours. n=1 gives Delta, r=q gives D."""
import numpy as np, mpmath as mp
from multiprocessing import Pool
mp.mp.dps = 40; M = mp.mpf
def ydat(co, E):
    x0 = sum(co.values()); a = sum(k*v for k, v in co.items()); x2 = sum(k*(k-1)*v for k, v in co.items()); b = E/(x0+a*a/(x2-a)); d = b*a/(x2-a); return a, {k: v*(b+k*d) for k, v in co.items()}
def quad(co, y, q, r, n):
    ks = list(co); m = len(ks); C = mp.zeros(2*m+3); mu = sum(k*y[k] for k in ks); G = lambda t, bc, by, cx: sum(co[k]*(k*t**(k-1)*bc+k*(k-1)*t**(k-2)*by*cx) for k in ks)
    for i, k in enumerate(ks):
        a = co[k]; h = lambda t: k*a*t**(k-1)
        C[i, i] = a; C[i, m+i] = n*a*q**k; C[m+i, m+i] = n*a*(1+(n-1)*r**k)
        C[i, 2*m] = h(M(1))*n*q; C[i, 2*m+1] = n*h(q); C[i, 2*m+2] = n*(n-1)*h(q)*q

        C[m+i, 2*m] = n*h(q)*(1+(n-1)*r); C[m+i, 2*m+1] = n*(h(M(1))*q+(n-1)*h(r)*q)
        C[m+i, 2*m+2] = n*(n-1)*(h(M(1))*r+h(r)*(1+(n-2)*r))
    o = M(1); g = 2*m
    C[g, g] = n*(G(o, o, o*q*q, o)+(n-1)*G(o, r, q*q, o))
    C[g, g+1] = n*(G(q, q, o, o)+(n-1)*G(q, q, r, o))
    # sum_i D_{v_i}F(u), sum_{l!=j} D_{v_j}F(v_l): b=v_i, c=v_j, y=v_l
    C[g, g+2] = n*(n-1)*(G(q, r, o, q)+G(q, o, r, q)+(n-2)*G(q, r, r, q))
    C[g+1, g+1] = n*(G(o, o, q, q)+(n-1)*G(r, o, q, q))

    C[g+1, g+2] = n*(n-1)*(G(o, q, q, r)+G(r, q, q, o)+(n-2)*G(r, q, q, r))
    # D_{v_j}F(v_i), D_{v_p}F(v_l), j!=i, p!=l
    s = G(o, o, r, r)+(n-2)*G(o, r, r, r)                                   # i=l
    s += G(r, r, o, o)+(n-2)*(G(r, r, o, r)+G(r, o, r, r)+G(r, r, r, o))+(n-2)*(n-3)*G(r, r, r, r)
    C[g+2, g+2] = n*(n-1)*s
    for i in range(2*m+3):
        for j in range(i): C[i, j] = C[j, i]
    v = mp.matrix([y[k] for k in ks]+[n*y[k] for k in ks]+[n*q*mu, n*q*mu, n*(n-1)*r*mu]); return C, v
def Phi(co, y, q, r, n):
    C, v = quad(co, y, q, r, n)
    if n == 1: C = C[:-1, :-1]; v = v[:-1]
    return (v.T*mp.lu_solve(C, v))[0]
def T(co, E, q, r, n=M(10)**-14):
    a, y = ydat(co, E); f = lambda t: sum(k*c*t**(k-1) for k, c in co.items()); p0 = sum(y[k]**2/co[k] for k in co)
    if n == 1: ld = lambda d, s, t: mp.log(1-(s/d)**2)
    else: ld = lambda d, s, t: (mp.log(1-t/d)+(t/d-(s/d)**2)/(1-t/d))
    L = (ld(M(1), q, r)-ld(a, f(q), f(r)))/2; return L-(Phi(co, y, q, r, n)-p0)/(2*n)+p0/2
if __name__ == '__main__':
    from lower_marks import parts; from cluster_test import Mix
    co = {2: M('.6'), 3: M('.36'), 8: M('.04')}; X = Mix(co); E = M('1.57'); mu = X.mu(E); f = {k: float(v) for k, v in co.items()}
    for q in ('.2', '.4', '.6', '.8'):
        q = M(q); L, K = parts(f, float(q)); print('q', q, '| n=1', mp.nstr(T(co, E, q, M(0), M(1)), 8), 'Delta', round(L+float(E)**2*K, 10), '| r=q', mp.nstr(T(co, E, q, q), 8), 'D', mp.nstr(X.dtyp(q, E, mu), 8), '| r=q^2+.02', mp.nstr(T(co, E, q, q*q+M('.02')), 6))
