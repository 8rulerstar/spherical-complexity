from tilt import *
from scipy.optimize import differential_evolution

def spectral(v,p,b):
    r=m-v/d
    pv=1-d/(1-r)
    A=d/(1-r)**2
    reg=d/((1-r)**2+r*b)*np.sqrt(4-b)*np.sqrt(b)/pi
    out=0.
    for rho in (.3,.5,.7,.8,.9,.95,.99,1.):
        theta=rho*b/A
        if rho<1:
            S=2/3*(rho**1.5*np.log((1+np.sqrt(rho))/(1-np.sqrt(rho)))+np.log1p(-rho)+rho)
        else:S=2/3*(1+2*np.log(2))
        out=np.maximum(out,(theta*(pv+reg-p) + theta**2*(1-p)**2/2-b**1.5*S/pi)/2)
    return out

def vc(v):
    dis=v/d-1
    return (np.log1p(dis)-dis+dis**2/2-np.log1p(u)+u-u*u/2)/2-(dis-u)*u*u/(2*(1+u))
def test(b,k):
    cut,args=geom(b,k)
    cut=round(cut-5e-5,5)
    def evaluate(x):
        v,p,h=x
        rows = [row(v,p,h,k,cut,tau,.15*tau,.31*tau) for tau in (.01,.02,.03,.05,.08)]
        return vc(v)+spectral(v,p,b)+max(0,*rows)
    op=differential_evolution(evaluate,[(v0-.04,v0+.04),(.15,.55),(d-b,d)],seed=31,tol=2e-9)
    return b,k,cut,op.fun,op.x,args
if __name__=='__main__':
    for b in (.003,.004,.005,.006):
        print(test(b,2.),flush=True)
