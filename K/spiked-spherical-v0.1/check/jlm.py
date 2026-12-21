"""Zero temperature 1RSB trial value, order parameter 0 on [0,q1) and a on [q1,1) (upper bound) for the maximum of f at fixed overlap m; p=5, r=1.45, m=.62. At m=0, r=0, p=3 it gives 1.6570."""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
def gs(p,m,r):
    t2=1-m*m; d1=lambda q:p*t2*(m*m+t2*q)**(p-1); d2=lambda q:p*(p-1)*t2**2*(m*m+t2*q)**(p-2)
    def P(v):
        a=np.exp(v[0]); q1=1/(1+np.exp(-v[2])); w=np.exp(v[1]); L=a*(1-q1)+w
        return .5*(d1(1)*L-quad(lambda q:d2(q)*a*(q-q1),q1,1)[0]+q1/L+np.log(L/w)/a)
    return r*m**p+min(minimize(P,x,method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-12,maxiter=4000,maxfev=4000)).fun for x in ([0,0,-1],[1,-1,-3],[0,-1,-2]))
if __name__=='__main__': print('p=3 pure ground state',gs(3,0,0)); print('p=5 slice maximum <=',gs(5,.62,1.45))
