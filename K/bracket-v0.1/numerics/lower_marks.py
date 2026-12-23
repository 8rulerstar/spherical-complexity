"""Floating point threshold E_low at which Delta(q;E) of formula (1.4) reaches zero for some q != 0."""
import numpy as np
from general_scan import closed
def parts(co, q):
    x0 = sum(co.values()); a = sum(k*v for k, v in co.items()); x2 = sum(k*(k-1)*v for k, v in co.items()); b = 1/(x0+a*a/(x2-a)); d = b*a/(x2-a); r = 1-q*q
    x1 = sum(k*v*q**(k-1) for k, v in co.items()); L = .5*np.log(r)-.5*np.log(1-(x1/a)**2); K = G = V = 0
    for k, v in co.items():
        y = v*(b+k*d); K = K+y*y*q**k/(v*(1+q**k)); G = G+k*y*q**(k-1)/(1+q**k); V = V+v*(k+k*(k-1)*q**(k-2)*r-k*q**k-k*k*q**(2*k-2)*r/(1+q**k))
    return L, K-r*G*G/V
def low(co):
    q = np.concatenate([np.linspace(-.9995, -.002, 40001), np.linspace(.002, .9995, 40001)]); L, K = parts(co, q)
    e = np.where(K > 0, np.sqrt(np.maximum(-L, 0)/np.where(K > 0, K, 1)), 9.); i = e.argmin(); return e[i], q[i]
