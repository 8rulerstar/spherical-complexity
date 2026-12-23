"""Discretized Crisanti-Sommers functional (floating point), used by ground_state_check.py."""
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool
from cluster_test import Mix, M
K = 90; T = 1-(1-np.linspace(0, 1, K+1))**2; T = T*(1-1e-4)
def CS(z, b):
    W = b*b*np.diff(np.append(z, z[-1]*0+z[-1]))[:K] if False else b*b*np.diff(z[:K+1]); tail = b*b*(z[K+1]-z[K]); w = np.diff(T); r = 1-T[K]
    def f(y):
        e = np.exp(y-y.max()) if False else y*y; x = np.cumsum(e); s = x[-1]+y0; x = x/s; dl = np.append(np.cumsum((x*w)[::-1])[::-1], 0)+r       # dl_i = int_{T_i}^1 x
        a, c = dl[:-1], dl[1:]; d = a-c; big = x > 1e-9; I = np.where(big, np.log(a/c)/np.where(big, x, 1), w/a)
        v = .5*(W@x+tail+I.sum()+np.log(r))

        gI = np.where(big, -np.log(a/c)/np.where(big, x, 1)**2, -0*w); ga = np.where(big, 1/(a*np.where(big, x, 1)), 0); gc = np.where(big, -1/(c*np.where(big, x, 1)), 0); sm = ~big; ga = np.where(sm, -w/a**2, ga)
        G = np.zeros(K+1); G[:-1] += ga; G[1:] += gc; gx = .5*(W+gI+w*np.cumsum(G[:-1])); ge = np.cumsum(gx[::-1])[::-1]/s-(gx@x)/s
        return v, ge*2*y
    y0 = 1e-3; best = np.inf
    for st in (np.r_[1., np.full(K-1, .03)], np.full(K, .1), np.r_[np.full(K-1, .02), 1.]):
        o = minimize(f, st, jac=True, method='L-BFGS-B', options=dict(maxiter=800, maxfun=1000, ftol=1e-13, gtol=1e-9)); best = min(best, o.fun)
    return best
def poly(co, q): return sum(a*q**k for k, a in co.items()), sum(a*k*q**(k-1) for k, a in co.items())
def job(a):
    co, E, b, be, d = a; g = np.append(T, 1.); F0 = CS(poly(co, g)[0], b); a1 = poly(co, 1.)[1]; R = []
    for q in (.1, .2, .3, .4, .5, .6, .7, .8, .9, .97):
        x, xp = poly(co, q); z = poly(co, q*q+(1-q*q)*g)[0]-xp*xp*(1-q*q)*g/a1; R.append((.5*np.log(1-q*q)+b*(be*x+d*q*xp)+CS(z, b)-F0, q))
    return E, b, F0, max(R)
