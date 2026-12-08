"""Finite-atom pair directions at the continuum tapered Jacobi end."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, minimize_scalar
from numpy.polynomial.legendre import leggauss

D = 2-2*.6721329759


def frame(length, energies):
    energies = np.asarray(energies, dtype=float)
    m = len(energies)
    ab, ws = leggauss(180)
    initial = np.r_[np.ones(m), -np.ones(m)] * math.sqrt(D)
    gram = np.zeros((m,m))
    for i, (left, right) in enumerate(((0., length/2.), (length/2., length))):
        def rhs(x, y):
            if i==0:
                f = 1/(1+x)
                potential = 2*f*f
            else:
                slope = -2/(length*(1+length/2))
                f = slope*(x-length)
                potential = f*f-slope
            return np.r_[y[m:], (potential-energies)*y[:m]]
        sol = solve_ivp(rhs, (left,right), initial, method="DOP853", rtol=3e-12,
                        atol=1e-14, dense_output=True)
        assert sol.success
        pos = (right-left)*ab/2+(left+right)/2
        psi = sol.sol(pos)[:m]
        gram += (right-left)/2*(psi*ws)@psi.T
        initial = sol.y[:,-1]
    return energies, initial[:m], initial[m:], (gram+gram.T)/2


def budget(data, weights):
    energies, psi, derivative, gram = data
    weights = np.asarray(weights)
    gram_values, gram_basis = np.linalg.eigh(gram)
    assert gram_values[0] > -1e-8
    sqrt_gram = (gram_basis*np.sqrt(np.maximum(0,gram_values)))@gram_basis.T
    mixer = (sqrt_gram*weights) @ sqrt_gram
    margin = 1-np.max(np.abs(np.linalg.eigvalsh(mixer)))
    if margin <= 1e-7:
        return 1e8+max(-margin,0)**2, margin
    cost = 0.
    for sign in (1,-1):
        alpha = weights*sign
        inverse = np.linalg.solve(np.eye(len(weights))+alpha[:,None]*gram,np.diag(alpha))
        q = psi@inverse@psi
        r = derivative@inverse@psi
        cost += -(derivative@inverse@derivative+(energies*psi)@inverse@psi)/2+q*r/2-q**3/6
    return cost,margin


def profile(length,y,grid):
    data = frame(length,grid)
    e0 = np.zeros(len(grid))
    e0[0] = y
    ref = budget(data,e0)
    def evaluate(x):
        return budget(data,np.r_[y-np.sum(x),x])[0]/ref[0]
    trials = (np.zeros(len(grid)-1),)
    optimum = min((minimize(evaluate,x, method='Nelder-Mead',
                            options={'maxiter':3000,'xatol':2e-9,'fatol':2e-11,
                                     'initial_simplex':x+np.vstack([np.zeros(len(x)),np.eye(len(x))*.007])})
                   for x in trials), key=lambda op:op.fun)
    weights = np.r_[y-np.sum(optimum.x),optimum.x]
    value,margin = budget(data,weights)
    return ref[0],value,margin,weights


if __name__ == "__main__":
    for length,y in [(2,.1),(2,.25),(4,.25),(8,.25),(8,.5)]:
        for grid in ((0,.2),(0.,-.1,.2),(0.,-.1,.1,.3,.8)):
            old,val,margin,weights=profile(length,y,grid)
            print('M,y',length,y,'nodes',grid,'baseline',old,'optimized',val,
                  'ratio',val/old,'Gram margin',margin,'weights',weights,flush=True)
