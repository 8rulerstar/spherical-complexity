"""Two-state Gaussian tilt for a Rayleigh diagonal and the next residual norm."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar
base=Path(__file__).resolve().parents[1]/'deep-lower'
sys.path.insert(0,str(base))
import rayleigh
oldgate=rayleigh.gate

def calc(q,x,y,m,v,a,t,eta):
    sign=np.array([1.,-1.]);scale=(1+sign*q)**-.5
    u=np.sqrt(v)*scale;alpha=sign*x*scale
    rho=1+sign*y-alpha*alpha
    M=m+u*alpha
    B=alpha*M+u*rho
    D=alpha*u
    diag=alpha*alpha*M+2*D*rho
    W=1-4*eta*rho
    d=2*eta*D*rho
    b=np.sum(diag+2*rho*d/W)-2*a
    c=np.sum(rho*rho/W)
    lam=-b/(2*c)
    logprob=(-2*eta*(v+a*a+t)+np.sum(eta*(B*B+D*D*rho)-
             np.log1p(-2*eta*rho)/2+d*d/W)-b*b/(4*c))
    return logprob+a*a/2+t-1-np.log(t),lam

def gate(q,x,y,m,v,a,t):
    def objective(eta):return calc(q,x,y,m,v,a,t,eta)[0]
    if abs(x)>2 or abs(y)>2:
        return oldgate(q,x,y,m,v,a)
    z=minimize_scalar(objective,bounds=(-.45,.105),method='bounded',options={'xatol':3e-7,'maxiter':32})
    eta=z.x
    h=1e-20
    fx=calc(q,x+1j*h,y,m,v,a,t,eta)[0].imag/h
    fy=calc(q,x,y+1j*h,m,v,a,t,eta)[0].imag/h
    return z.fun,np.array([fx,fy]),eta,calc(q,x,y,m,v,a,t,eta)[1]

def run(e,b,v,c3,c4,a,t,qs,mode='leg'):
    try:
        rayleigh.gate=lambda q,x,y,m,v,a:gate(q,x,y,m,v,a,t)
        j,sol=rayleigh.evaluate(e,b,v,c3,c4,a,qs,mode)
    finally:
        rayleigh.gate=oldgate
    return j-(t-1-np.log(t))/2,sol
def one_check():
    # Direct channel Gaussian expectations and closed Rayleigh formula must agree at eta=0.
    for q,x,y in [(0,0,0),(.4,.17,.2),(.9,.08,.51)]:
        g=calc(q,x,y,1.52,.551,-.125,1.,0)[0]
        assert abs(g-oldgate(q,x,y,1.52,.551,-.125)[0])<1e-12
    for t in [.87,.95,1.,1.05]:
        eta=(1-1/t)/2;a=-.125
        v,lam=calc(0,0,0,1.516,.56,a,t,eta)
        assert abs(v)<2e-14 and abs(lam-a*(1-4*eta)/2)<3e-15
if __name__=='__main__':
    import warnings
    warnings.filterwarnings('ignore',category=RuntimeWarning)
    one_check()
    qs=[.025,.10,.35,.55,.7,.82,.89,.93,.97]
    for e in [.758,.759,.76]:
        for b,v,a,t in [(.048,.55,-.12,.98),(.047,.555,-.125,.975),(.047,.55,-.114,.965),(.049,.558,-.125,.965),(.045,.56,-.116,.95)]:
            j,z=run(e,b,v,.0845,-.01465,a,t,qs)
            print(e,b,v,a,t,'J',round(j,8),'pair',*[round(k[0],8) for k in z],flush=True)
