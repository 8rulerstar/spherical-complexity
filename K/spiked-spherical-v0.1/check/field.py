"""Stronger bound: also fix the gradient G_k of noise_k at v (typical: |G_k|^2 = k beta_k, G_2 orthogonal to G_p).
alpha_k = overlap of the direction w of u (off v) with G_k/|G_k|.
For k=2 the functionals (uMu, slope, vMv, G_w) span only 3 dimensions, so y_2, z_2 are written through
W = noise_2(w) (variance c) and alpha_2; a 4x4 inverse is singular there."""
import numpy as np
from scipy.optimize import minimize
from spiked import Phi
def prec4(k,m):
    t=np.sqrt(1-m*m); q=m**(k-1)
    C=np.array([[1,0,m**k,k*q*t],[0,k,k*q*t,k*(k-1)*m**(k-2)*t*t-k*m**k],[m**k,k*q*t,1,0],[k*q*t,k*(k-1)*m**(k-2)*t*t-k*m**k,0,k]],float)
    return np.linalg.inv(C)
def expo_field(m,c,p,r2,rp,E=None):
    b=1-c; t=np.sqrt(1-m*m); B=2*c+p*(p-1)*b; S=r2*m**2+rp*m**p; zt=-(2*r2*m+p*rp*m**(p-1))*t
    Ap=2*c*t*t+p*b*(1-m**(2*p-2)); P=prec4(p,m)/b; gp=np.sqrt(p*b); g2=np.sqrt(2*c)
    def val(yp,W,a2,ap):
        s=a2*a2+ap*ap
        if s>=1-1e-12: return -1e3*(1+s)
        y2=m*t*g2*a2+t*t*W; z2=(t*t-m*m)*g2*a2-2*m*t*W
        x=np.array([yp,zt-z2,0,ap*gp]); w=x@P@x-ap*ap+(W*W/c if c>0 else 0)
        n2=2*c*m*m+p*b*m**(2*p-2); cr=m*g2*a2+m**(p-1)*gp*ap
        return .5*np.log(1-m*m)+.5*np.log(1-s)+.5*np.log(np.e*B/Ap)-(n2-cr**2)/(2*Ap)-.5*w+Phi((2*(y2+r2*m**2)+p*(yp+rp*m**p))/np.sqrt(B))
    fE=lambda W,a2:E-S-(m*t*g2*a2+t*t*W)
    if c==0: un=(lambda q:(q[0],0,0,q[1])) if E is None else (lambda q:(E-S,0,0,q[0])); n=2 if E is None else 1
    else: un=(lambda q:tuple(q)) if E is None else (lambda q:(fE(q[0],q[1]),q[0],q[1],q[2])); n=4 if E is None else 3
    rng=np.random.default_rng(0); X=[rng.uniform(-.55,.55,n) for _ in range(6)]+[np.zeros(n)]
    best=min((minimize(lambda q:-val(*un(q)),x,method='BFGS') for x in X),key=lambda r:r.fun)
    return -best.fun,un(best.x)
