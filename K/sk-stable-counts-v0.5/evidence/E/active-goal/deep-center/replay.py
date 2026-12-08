"""Independent direct Gaussian row quadratures and sparse-energy identity checks."""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,logsumexp
from scipy.optimize import minimize
import central as ce
from central import R
p=Path(__file__).parent
# Direct integrated MGF with the sign-weighted mixture of logarithms.
x,wt=roots_legendre(119);x=.055+(x+1)*(8.5-.055)/2
m=1.51;r=np.sqrt(.537);u=(x-m)/r;t=(x-m)/.7
weight=wt*np.exp(-(x-.755)**2/2+.26290415929043*t-.131386205766*t*t+.076*t**3-.0142*t**4)
weight/=weight.sum()
l=np.log(weight)[:,None]+np.log(weight)
field=u[:,None]+u;prod=u[:,None]*u
def pressure(u,w):
    y=u*field+w*prod
    return logsumexp(l+y),logsumexp(l-y)
def gate(q,A,C,m):
    # Matrix trace of the actual conditioned GOE with explicit spin and field Gram matrices.
    Q=np.array([[1.,q],[q,1.]])
    R0=np.array([[0.,A],[A,0.]])
    V=np.array([[m,m*q+r*A],[m*q+r*A,m]])
    H=R0*m+r*np.array([[1.,C],[C,1.]])
    inv=np.linalg.inv(Q)
    mu=np.diag(R0.T@inv@H+H.T@inv@R0-R0.T@inv@V@inv@R0)
    residual=np.array([[1.,C],[C,1.]])-R0.T@inv@R0
    num=2*np.mean((residual*residual))
    correction=.139**2/2-(mu.mean()+.139)**2/(2*num)
    w=(1+q)/2
    cross=q*m*m+2*m*r*A+r*r*C
    den=1-q*q
    return (-w*np.log(2*w)-(1-w)*np.log(2*(1-w))-.5*np.log(den)+
            (q*cross-q*q*(m*m+r*r))/den+
            np.trace(inv@V@inv@V)/4-m*m/2+correction)
def direct(q,A,C,m):
    ps=pressure(A,C)
    return gate(q,A,C,m)-2*A*A-C*C+(1+q)*ps[0]/2+(1-q)*ps[1]/2

def main():
    c=ce.coeffs(ce.moments(32,28,63),32)
    for x,y in [(.04,.025),(.18,.09),(-.15,.20),(.23,-.20)]:
        got=pressure(x,y);bound=ce.pressure(c,R(x),R(y),32)
        assert all(-2e-11<float(t.mid())-z<.001 for z,t in zip(got,bound))
    for mm in [1.51,1.5056]:
        for q in [.012,.04]:
            sol=minimize(lambda b:-direct(q,b[0],b[1],mm),[.7*q,.5*q],method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-14})
            assert sol.success and -sol.fun/q**2<-.005
            print('signed-law quadrature',mm,q,-sol.fun,-sol.fun/q**2)
    # Explicit finite-dimensional identity behind the deterministic repair lemma.
    rng=np.random.default_rng(104729)
    for n in [6,8]:
        A=rng.standard_normal((n,n));A=(A+A.T)/np.sqrt(2*n);np.fill_diagonal(A,0)
        x=rng.choice([-1.,1.],n);h=x*(A@x)
        for k in range(1,2**n):
            mask=(np.array([k>>j for j in range(n)])&1)>0
            y=x.copy();y[mask]*=-1
            dx=.5*(y@A@y-x@A@x)
            pred=-2*h[mask].sum()+2*x[mask]@A[mask][:,mask]@x[mask]
            assert abs(pred-dx)<2e-13
    print('exhausted flip-set identities',2**6+2**8-2)
if __name__=='__main__':main()
