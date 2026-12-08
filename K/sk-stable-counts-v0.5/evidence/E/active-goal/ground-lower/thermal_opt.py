"""Numerical multi-step thermal comparison, with a unit-mass final interval."""
import numpy as np
from scipy.optimize import minimize
from numpy.polynomial.hermite import hermgauss
from scipy.interpolate import CubicSpline
from pathlib import Path
import csv
P=Path(__file__).absolute().parent
def trial(v,e,points=65,dx=.017,order=3):
    beta=v[0];qs=np.r_[0.,v[1:order+1]];masses=v[order+1:2*order+1]
    x=np.arange(0,9,dx);z,weight=hermgauss(points);weight/=np.sqrt(np.pi)
    f=np.logaddexp(beta*x,-beta*x)/beta+beta*(1-qs[-1])/2
    charge=beta*(1-qs[-1]**2)/4
    for j in reversed(range(order)):
        a,b,p=qs[j],qs[j+1],masses[j]
        if a>=b or p<=0:return 1e2
        width=b-a;d=np.abs(x[:,None]+np.sqrt(2*width)*z[None,:])
        if j==0:d=d[:1]
        sf=CubicSpline(x,f,bc_type=((1,0.),(1,1.)))
        y=sf(np.minimum(d,x[-1]))+np.maximum(0,d-x[-1])
        f=np.log(np.exp(p*y)@weight)/p
        charge+=p*(b*b-a*a)/4
    return beta*(f[0]-charge-e)
if __name__=='__main__':
 for e,b0 in [(.76,5.),(.762,7.)]:
    v=[b0,.5,.82,.951,.35,1.05,2.3]
    def fn(v):return trial(v,e)
    cons=[{'type':'ineq','fun':lambda v:np.r_[np.diff(v[1:4])-.005,np.diff(v[4:])-.005,v[0]-v[-1]-.005]}]
    res=minimize(fn,v,method='SLSQP',bounds=[(3.5,13),(.15,.85),(.5,.985),(.75,.999),(.15,1.5),(.35,3.8),(.7,8.)],constraints=cons,options={'ftol':2e-12,'maxiter':130})
    print(e,res.success,res.x,trial(res.x,e,125,.008),flush=True)
