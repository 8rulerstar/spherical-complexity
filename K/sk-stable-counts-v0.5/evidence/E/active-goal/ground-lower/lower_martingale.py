"""Floating quadrature for the time-changed fixed-mass martingale."""
import numpy as np
from scipy.special import ndtr,roots_legendre
from scipy.optimize import minimize_scalar
from math import sqrt,pi,exp
def value(c,n=90):
    t,w=roots_legendre(n);z=(t[:,None]+1)/2; wt=w/2
    y=(t[None,:]+1)*6.5;wy=w*6.5
    sd=z*z;st=np.sqrt(1-z**4);mu=c*st*sd*y
    plus=np.exp(mu+(c*sd)**2/2)*ndtr(st*y+c*sd)
    minus=np.exp(-mu+(c*sd)**2/2)*ndtr(-st*y+c*sd)
    Z=plus+minus;Z0=2*exp(c*c/2)*ndtr(c)
    B=4*c*sd*plus*minus/Z**2+sqrt(2/pi)*np.exp(-.5*(st*y)**2)/Z
    density=sqrt(2/pi)*np.exp(-.5*(sd*y)**2)*Z/Z0
    m1=(density*B)@wy; m2=(density*B**2)@wy
    return wt@(4*z[:,0]**2*m1*np.sqrt(m2))
if __name__=='__main__':
 for c in [0,.2,.4,.6,.8,1.]: print(c,value(c))
 res=minimize_scalar(lambda c:-value(c),bounds=(0,1.3),method='bounded')
 print(res.x,value(res.x,140))
