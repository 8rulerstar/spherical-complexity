"""Independent non-certified half-line quadrature for the altered one-state exponent."""
import numpy as np
from scipy.special import roots_laguerre,logsumexp
from scipy.optimize import brentq
b=.001;k=.025;g=-.3549;e=.75
x,w=roots_laguerre(125);dw=np.log(w)+x+np.log(.24);x=b+.24*x
psi=((x-b-2.3)**2-1.82)**2
def law(l):
    h=dw-.5*np.log(2*np.pi)-(x-e)**2/2+l*x+g*x*x-k*psi
    p=logsumexp(h);return np.exp(h-p),p
l=brentq(lambda l:law(l)[0]@x-1.5,1.7,1.8,xtol=2e-15)
p,lp=law(l);v=p@(x*x)-2.25;Y=p@psi;J=np.log(2)-e*e/2+lp-1.5*l-g*(2.25+v)+k*Y
assert .01029223657<J<.01029223659 and .49600023133<v<.49600023135
print('separate half-line computation',l,v,Y,J)
