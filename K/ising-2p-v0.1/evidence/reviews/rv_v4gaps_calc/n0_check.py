# Independent check of v4-gaps 2: n_rho(0) = k*/m* = (2 - ybar)/V_y for 0<c<1, q=0, b=0, a = e_+.
# k*, m* from the v3 1.6 definition: full (non-symmetric) maximisation of eq. D with the beta-tilted
# block rate J^beta (T Lemma B(vi)+(v)), m* = -d/dbeta of the maximum (finite difference), k* = 2 - B_++(s2*).
# ybar, V_y from the 1-config annealed problem (A:101, A:181-182). No product/regression shortcut is used.
import numpy as np, sys
from scipy.special import ndtr, log_ndtr
from scipy.optimize import brentq, root, minimize

GLx, GLw = np.polynomial.legendre.leggauss(240)
SQ2PI = np.sqrt(2*np.pi)

def phi(t): return np.exp(-t*t/2)/SQ2PI

def Phi2(a, b, r):
    # P(X<=a, Y<=b), standard bivariate normal with correlation r
    lo = min(a, 0.0) - 11.0
    t = 0.5*(a-lo)*GLx + 0.5*(a+lo); w = 0.5*(a-lo)*GLw
    return float(np.sum(w*phi(t)*ndtr((b - r*t)/np.sqrt(1-r*r))))

def grad_logPhiC(x, C):
    s1, s2 = np.sqrt(C[0,0]), np.sqrt(C[1,1]); r = C[0,1]/(s1*s2)
    a, b = x[0]/s1, x[1]/s2
    P = Phi2(a, b, r)
    ga = phi(a)*ndtr((b - r*a)/np.sqrt(1-r*r))/s1
    gb = phi(b)*ndtr((a - r*b)/np.sqrt(1-r*r))/s2
    return np.log(P), np.array([ga, gb])/P

def JC(u, C):
    # J_C(u) = min_lam 1/2 lam'C lam + log Phi_C(u + C lam); returns J and dJ/du
    f = lambda lam: lam + grad_logPhiC(u + C@lam, C)[1]
    sol = root(f, -0.3*np.ones(2), method='hybr', tol=1e-14)
    lam = sol.x
    if (not sol.success) or np.max(np.abs(f(lam))) > 1e-10:
        L = lambda l: 0.5*l@C@l + grad_logPhiC(u + C@l, C)[0]
        gL = lambda l: C@l + C@grad_logPhiC(u + C@l, C)[1]
        m = minimize(L, np.zeros(2), jac=gL, method='BFGS', options={'gtol': 1e-12})
        sol = root(f, m.x, method='hybr', tol=1e-14); lam = sol.x
        if np.max(np.abs(f(lam))) > 1e-9:
            raise RuntimeError('inner')
    lp, g = grad_logPhiC(u + C@lam, C)
    return 0.5*lam@C@lam + lp, g

def Kk(q, d1, d2, d1q, d2q):
    # SM:60-61 limit covariance, unit xi: d1=xi'(1), d2=xi''(1), d1q=xi'(q), d2q=xi''(q); order (h+,h-,h'+,h'-)
    w = {1: (1+q)/2, -1: (1-q)/2}; sg = [1, -1, 1, -1]; side = [0, 0, 1, 1]
    K = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            ri, rj = sg[i], sg[j]
            if side[i] == side[j]:
                K[i, j] = (w[ri]*d1 if ri == rj else 0) + w[ri]*w[rj]*d2
            else:
                K[i, j] = (ri*w[ri]*d1q if ri == rj else 0) + ri*rj*w[ri]*w[rj]*d2q
    return K

def setup(c, p, q=0.0):
    K2 = Kk(q, 1, 1, q, 1)
    Kp = Kk(q, p/2, p*(p-1)/2, p*q**(p-1)/2, p*(p-1)*q**(p-2)/2)
    return K2, Kp

def Vmax(c, p, e, beta, b=0.0, q=0.0, x0=None):
    K2, Kp = setup(c, p, q)
    K2p = np.linalg.pinv(K2); Kpi = np.linalg.inv(Kp)
    w = {1: (1+q)/2, -1: (1-q)/2}
    R = lambda al, be: np.array([al/2, al/2, be/2, be/2]); d = np.array([1., -1, 1, -1])
    idx = {1: [0, 2], -1: [1, 3]}
    blocks = {}
    for sgm in (1, -1):
        Ct = np.zeros((4, 4))
        Ct[:2, :2] = c*np.array([[1, sgm*q], [sgm*q, 1]])
        Ct[2:, 2:] = (1-c)*(p/2)*np.array([[1, sgm*q**(p-1)], [sgm*q**(p-1), 1]])
        a = np.array([1, sgm, 0, 0])/(2*np.sqrt(c*w[1]))
        sx2 = a@Ct@a
        Ctb = Ct - 2*beta*np.outer(Ct@a, Ct@a)/(1+2*beta*sx2)
        P = np.hstack([np.eye(2), np.eye(2)])
        blocks[sgm] = (-0.5*np.log(1+2*beta*sx2), P@Ctb@P.T)
    def unpack(x):
        y, Z = x[0], x[1:]
        Eh, Ehp = Z[0]+Z[1], Z[2]+Z[3]
        s2 = R(2*(e - Eh/p), 2*(e - Ehp/p)) + y*d
        return s2, Z
    def obj(x):
        s2, Z = unpack(x)
        val = -0.5*s2@K2p@s2/c - 0.5*Z@Kpi@Z/(1-c)
        gs2 = -K2p@s2/c; gZ = -Kpi@Z/(1-c)
        for sgm in (1, -1):
            ii = idx[sgm]; t = (s2+Z)[ii]
            u = t/w[sgm] - b
            if np.min(u) <= 1e-6:
                return 1e6, np.zeros(5)
            c0, Cy = blocks[sgm]
            J, gJ = JC(u, Cy)
            val += w[sgm]*(c0 + J)
            gs2[ii] += gJ; gZ[ii] += gJ
        # chain rule to x = (y, Z)
        gy = gs2@d
        # s2 depends on Z through R(2(e-Eh/p), ...): d s2/d Z_k
        dR_h = -np.array([1, 1, 0, 0])/p; dR_hp = -np.array([0, 0, 1, 1])/p
        gZtot = gZ.copy()
        gZtot[0] += gs2@dR_h; gZtot[1] += gs2@dR_h
        gZtot[2] += gs2@dR_hp; gZtot[3] += gs2@dR_hp
        return -val, -np.concatenate([[gy], gZtot])
    if x0 is None:
        x0 = np.array([0.05, 0.03, -0.02, 0.04, 0.01])
    res = minimize(obj, x0, jac=True, method='BFGS', options={'gtol': 1e-11, 'maxiter': 2000})
    s2, Z = unpack(res.x)
    return -res.fun, s2, Z, res

def J1(u):
    t = brentq(lambda t: t + np.exp(-t*t/2 - 0.5*np.log(2*np.pi) - log_ndtr(t)) - u, -40, 40, xtol=1e-15)
    s = np.exp(-t*t/2 - 0.5*np.log(2*np.pi) - log_ndtr(t))
    return log_ndtr(t) + s*s/2, t, s

def annealed(c, p, e, b=0.0):
    xi1 = c + p*(1-c)/2
    f = lambda y2: -(J1((2*y2 + p*(e-y2) - b)/np.sqrt(xi1))[0] - y2**2/c - (e-y2)**2/(1-c))
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(f, bounds=(-1.0, p*e/(p-2) - 1e-6), method='bounded', options={'xatol': 1e-13})
    y2 = r.x; Sig = np.log(2) - r.fun
    rr = 2*y2 + p*(e-y2); us = (rr - b)/np.sqrt(xi1)
    _, t, s = J1(us); Vg = 1 - s*(t+s)
    ybar = 2*y2/np.sqrt(c); Vy = 1 - (c/xi1)*(1-Vg)
    return Sig, ybar, Vy

if __name__ == '__main__':
    cases = [(0.9, 4), (0.9, 3), (0.8, 6)]
    es = [0.55, 0.62, 0.67]
    for c, p in cases:
        for e in es:
            Sig, ybar, Vy = annealed(c, p, e)
            V0, s2, Z, res = Vmax(c, p, e, 0.0)
            kst = 2 - (s2[0] + s2[2])/(2*np.sqrt(c)*0.5)
            kst_m = 2 - (s2[1] + s2[3])/(2*np.sqrt(c)*0.5)
            ms = []
            for h in (2e-3, 1e-3):
                Vp = Vmax(c, p, e, h, x0=res.x)[0]; Vm = Vmax(c, p, e, -h, x0=res.x)[0]
                ms.append(-(Vp - Vm)/(2*h))
            mst = (4*ms[1] - ms[0])/3  # Richardson
            asym = max(abs(s2[0]-s2[1]), abs(s2[2]-s2[3]), abs(Z[0]-Z[1]), abs(Z[2]-Z[3]))
            print(f"c={c} p={p} e={e}: conv={res.success} |grad|={np.max(np.abs(res.jac)):.1e} sym-defect={asym:.1e} "
                  f"Vmax+2log2-2Sig={V0 + 2*np.log(2) - 2*Sig:+.1e} | k*={kst:.10f} (minus blk {kst_m:.10f}) 2-ybar={2-ybar:.10f} | "
                  f"m*={mst:.10f} (h=2e-3:{ms[0]:.10f}) V_y={Vy:.10f} | n0={kst/mst:.10f} (2-ybar)/V_y={(2-ybar)/Vy:.10f} diff={kst/mst-(2-ybar)/Vy:+.1e}",
                  flush=True)
