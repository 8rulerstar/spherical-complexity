"""rsb1.py 의 대조: (1) 정수 x = 2,3,4 에서 복제를 하나씩 놓은 전체 공분산 행렬(F_k, 기울기의 span 성분)로 계산한 지수, (2) x = 2 는 Delta, (3) x -> 1 의 기울기는 typical_neighbours.T(q,q)."""
import sys, numpy as np, mpmath as mp; sys.path.insert(0, '../../21-general-mixture'); from rsb1 import *; import typical_neighbours as tn; mp.mp.dps = 50
def direct(m, n, q, y):
    U = np.linalg.cholesky((1-float(q))*np.eye(n)+float(q)*np.ones((n, n))); ks = m.ks; c = [float(m.co[k]) for k in ks]; A, B = float(m.A), float(m.B); y = [float(a) for a in y]; mu = sum(k*a for k, a in zip(ks, y)); K = len(ks); N = K+n; C = np.zeros((n*N, n*N)); v = np.zeros(n*N)
    for a in range(n):
        v[a*N:(a+1)*N] = np.r_[y, mu*U[a]]
        for b in range(n):
            g = U[a]@U[b]; Z = np.zeros((N, N))
            for i, k in enumerate(ks): Z[i, i] = c[i]*g**k; Z[i, K:] = k*c[i]*g**(k-1)*U[a]; Z[K:, i] = k*c[i]*g**(k-1)*U[b]; Z[K:, K:] += k*c[i]*g**(k-1)*np.eye(n)+k*(k-1)*c[i]*g**(k-2)*np.outer(U[b], U[a])
            C[a*N:(a+1)*N, b*N:(b+1)*N] = Z
    w, V = np.linalg.eigh(C); ok = w > 1e-11; t = V.T@v; assert abs(t[~ok]).max(initial=0) < 1e-8; Q = U@U.T; X = sum(k*ci*Q**(k-1) for k, ci in zip(ks, c))/A; return n*(np.log(B/A)/2+mu**2/4/B)+np.linalg.slogdet(Q)[1]/2-np.linalg.slogdet(X)[1]/2-(t[ok]**2/w[ok]).sum()/2
R = np.random.default_rng(0)
for nm in 'AB':
    co, Ec, q0 = MODS[nm]; m = Mod(co); E = M(Ec); e = 0
    for _ in range(6):
        q = M(R.uniform(.1, .8)); y = [a+M(R.normal()*.05) for a in m.y0(E)]
        for n in (2, 3, 4): e = max(e, abs(float(m.s(M(n)+M(10)**-30, q, y))-direct(m, n, q, y)))
    h = M(10)**-12; s1 = lambda q: (m.s(1+h, q, m.y0(E))-m.s(1-h, q, m.y0(E)))/2/h-m.sig(E); t = max(abs(s1(M(q))-tn.T(m.co, E, M(q), M(q), M(10)**-20)) for q in ('.2', q0, '.7')); print(nm, '정수 x 의 직접 계산과의 차 %.1e' % e, '| x=1 기울기와 T 의 차 %s' % mp.nstr(t, 2), '| s(1) - Sigma', mp.nstr(m.s(1+M(10)**-30, M('.3'), m.y0(E))-m.sig(E), 2))
