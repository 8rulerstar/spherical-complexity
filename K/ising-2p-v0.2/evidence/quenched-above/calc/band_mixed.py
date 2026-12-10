# Band-coordinate law at the scalar optimum of U(e), Ising 2+p mixture (and SK check).  [Num, floating point]
# For the optimizer (hb, v) of U and its K-tilt (alpha, lam, gamma):
#   atom p = s/(s+k), s = v/k - 1, k = 2 - hb ; r_sp = hb - v/k (needs |r_sp|<1)
#   band coordinate X = sqrt(p) S W + sqrt(1 - p(1+k^2/v)) Z,  W = 1 + k (g - hb)/v,
#   g | y ~ N((rho_c y + alpha tau^2)/Dg, tau^2/Dg),  y ~ N(A1/P, 1/P) truncated to y>=0.
# Output: sanity moments, cutoff coordinate kappa = W0(y=0), A1, and max_w |E cos(wX) - exp(-w^2/2)|.
# usage: python band_mixed.py c p de1 de2 ...      (c=1 -> SK branch, de relative to e_c)
import os
for k_ in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k_]="1"
import sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'spectral'))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import log_ndtr
from scipy.stats import norm

def s_of(t): return np.exp(norm.logpdf(t)-log_ndtr(t))
OM = np.linspace(0.05, 12, 600)

def trunc_moments(mu, sd):
    a = -mu/sd; lam = s_of(-a)  # phi(a)/(1-Phi(a)) = s_of(-a)
    mean = mu+sd*lam; var = sd*sd*(1+a*lam-lam*lam); return mean, var

def cos_stat(W0, sigW, mu, sd, p, resid):
    # E cos(w X), X = sqrt(p) S W + sqrt(resid) Z, W = W0(y) + sigW*zeta, y ~ N(mu,sd^2)|_{y>=0}
    Z = 1-norm.cdf(-mu/sd)
    out = []
    for w in OM:
        a = w*np.sqrt(p)
        f = lambda y: np.cos(a*W0(y))*norm.pdf(y, mu, sd)/Z
        I = quad(f, 0, mu+12*sd, limit=400, epsabs=1e-13)[0]
        out.append(I*np.exp(-a*a*sigW*sigW/2)*np.exp(-resid*w*w/2)-np.exp(-w*w/2))
    out = np.array(out); i = np.argmax(np.abs(out)); return out[i], OM[i]

def run_mixed(c, p, des):
    from mixspec import Mix, fcost
    m = Mix(c, p); Df = lambda e: m.D(e)[0]
    et = brentq(Df, 0.55, 0.9, xtol=1e-11)
    print('c=%g p=%d E_t=%.8f' % (c, p, et), flush=True)
    for de in des:
        t0 = time.time(); e = et+de
        D, hbA, rA, S = m.D(e); Uv, hb = m.U(e, hbA); r = m.r_of(e, hb); k = 2-hb
        Vy = m.Vy(hb, r)
        g = lambda v: m.K(hb, r, v)[0]+fcost(v/k-1)
        res = minimize_scalar(g, bounds=(min(k, Vy), max(k, Vy)), method='bounded', options={'xatol': 1e-12})
        v = res.x; Kv, q = m.K(hb, r, v); al, la, ga = q[0], q[1], 0.5-np.exp(q[2])
        tau2, rc = m.tau2, m.rc; Dg = 1-2*ga*tau2; A2 = ga*rc**2/Dg; A1 = la+al*rc/Dg; P = 1/m.x1-2*A2
        mu, sd = A1/P, 1/np.sqrt(P)
        ym, yv = trunc_moments(mu, sd)
        gm = (rc*ym+al*tau2)/Dg; gv = (rc/Dg)**2*yv+tau2/Dg
        s = v/k-1; pa = s/(s+k); rsp = hb-v/k; resid = 1-pa*(1+k*k/v)
        W0 = lambda y: 1+k*((rc*y+al*tau2)/Dg-hb)/v; sigW = (k/v)*np.sqrt(tau2/Dg)
        dmax, wmax = cos_stat(W0, sigW, mu, sd, pa, resid)
        print('de=%.4f e=%.6f D=%.5e Sigma=%.8f U=%.8f hbU=%.6f v*=%.6f Vy=%.6f | E[g]-hb=%.1e E[y]-r=%.1e Var g-v=%.1e | '
              's=%.5f atom=%.6f r_sp=%.4f resid=%.4f kappa=W0(0)=%.5f A1=%.4f sigW=%.4f | max|dcos|=%.3e at w=%.2f (%.0fs)'
              % (de, e, D, S, Uv, hb, v, Vy, gm-hb, ym-r, gv-v, s, pa, rsp, resid, W0(0.0), A1, sigW, dmax, wmax, time.time()-t0), flush=True)

def run_sk(des):
    # SK branch (evidence/F/optimizer/PROOF.md formulas); field H ~ N(lam/a, 1/a) truncated at 0, mean m, var v.
    def V0(m):  # precision-one variance at mean m
        t = brentq(lambda t: t+s_of(t)-m, -40, 40); return 1-m*s_of(t)
    def Dfun(e): m = 2*e; return V0(m)-(2-m)
    ec = brentq(Dfun, 0.6, 0.75, xtol=1e-13); print('SK e_c=%.10f' % ec, flush=True)
    for de in des:
        e = ec+de; m = 2*e; d = 2-m
        def vmap(v):
            s = v/d-1; a = 1+s*s/(d*(1+s)); M = m*np.sqrt(a)
            t = brentq(lambda t: t+s_of(t)-M, -40, 40); return (1-M*s_of(t))/a, a, t
        v = brentq(lambda v: vmap(v)[0]-v, d*(1+1e-12), V0(m), xtol=1e-15)
        _, a, t = vmap(v); s = v/d-1; pa = s/(s+d); resid = 1-pa*(1+d*d/v); mu, sd = t/np.sqrt(a), 1/np.sqrt(a)
        W0 = lambda y: 1+d*(y-m)/v
        dmax, wmax = cos_stat(W0, 0.0, mu, sd, pa, resid)
        print('de=%.4f e=%.6f v*=%.12f atom=%.12f resid=%.4f kappa=1-dm/v=%.5f t=%.4f | max|dcos|=%.3e at w=%.2f'
              % (de, e, v, pa, resid, W0(0.0), t, dmax, wmax), flush=True)

if __name__ == '__main__':
    c = float(sys.argv[1]); des = [float(x) for x in sys.argv[3:]]
    if c == 1.0:
        run_sk(des)
    else:
        run_mixed(c, int(sys.argv[2]), des)
