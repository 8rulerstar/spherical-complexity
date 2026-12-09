"""Floating local extrema of the finite-histogram partner comparison."""
from histogram_tilt import dual
from scipy.optimize import minimize
import numpy as np
for f in [.003,.004,.005,.006,.008,.01]:
    p=None
    def obj(z):
        global p
        val,p=dual(f,*z,p)
        return -val
    initial=[1.51-2.04*np.sqrt(f),1.1*np.sqrt(f)]
    res=minimize(obj,initial,method='Nelder-Mead',options={'xatol':2e-6,'fatol':1e-10,'maxiter':120})
    val,p=dual(f,*res.x,p)
    print(f,*res.x,val,*np.round(p,7),flush=True)
