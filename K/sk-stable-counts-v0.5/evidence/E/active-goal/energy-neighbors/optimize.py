"""Search a positive entropy credit from noisy flips of moderately weak spins."""
import math
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq, differential_evolution
from scipy.stats import norm
from functools import lru_cache
def entropy(x):return -x*math.log(x)-(1-x)*math.log1p(-x) if 0<x<1 else 0.
def D(x,p):return x*math.log(x/p)+(1-x)*math.log((1-x)/(1-p))
@lru_cache(None)
def annealed(e):
    m=2*e;t=brentq(lambda t:t+norm.pdf(t)/ndtr(t)-m,-3,4)
    return t,math.log(2*ndtr(t))+.5*t*t-t*m+m*m/4
def eval_(x,e,be,target,verbose=False):
 a,b,th,lp,eta=x
 if b<=a or th>=.4:return -1
 p=math.exp(lp);t,A=annealed(e)
 pi=(ndtr(b-t)-ndtr(a-t))/ndtr(t)
 pars={.760:(.35869255451929,1.67567610569261),.762:(.36614549445330,1.69668308938785),.763:(.36985977549720,1.70733107724778)}
 rawpi=pi
 u,linear=pars[e];d=2-2*e
 quad=-u*u/(2*(1+u)*d);prec=1-2*quad
 height=linear/prec;sd=1/prec**.5
 pi=(ndtr((b-height)/sd)-ndtr((a-height)/sd))/ndtr(height/sd)
 angular=(math.log(2*ndtr(linear/prec**.5))-.5*math.log(prec)+linear*linear/(2*prec)+e*e
          -linear*(2*e)-quad*((2*e)**2+d*(1+u))
          -(math.log1p(u)-u+u*u/2)/2)
 if min(pi,rawpi)<=th:return -1
 # squared row mass of top th-fraction and full op norm bound
 z=ndtri(1-th/2);row=th+2*z*norm.pdf(z)+.0001
 # A_i is biased by at most eta*a/4 except on the listed fraction
 row=th+2*z*norm.pdf(z)+.0001
 d=.0001;net=.01
 slack=math.sqrt(4*(entropy(d)+d*math.log(1+2/net)))+.0001
 squared=((row**.5+slack)/(1-net))**2
 drift=16*squared*th*p*p/(eta*a)**2
 tcrit=((1-eta)*a/4)**2/(p*(1-p)*row)
 if drift>=d or tcrit<3:return -1
 fluct=(th*1.0001/row)*ndtr(-tcrit**.5)
 err=drift+fluct
 gain=th*(entropy(p)-2*be*p*(b+2.001*p))-entropy(min(err,.5))
 rare=target-min(A-D(th,rawpi),angular-D(th,pi))
 if verbose:return dict(gain=gain,rare=rare,row=row,theta=th,p=p,a=a,b=b,eta=eta,err=err,Pi=pi,sigma=A,angular=angular)
 return min(gain,rare)
if __name__=='__main__':
 for e,be,target in [(.760,5.24,.0255189959),(.762,7.12,.0135286275),(.763,(2/(3*(.763167018134-.763)))**(1/3),(1.5*(.763167018134-.763))**(2/3))]:
  rr=differential_evolution(lambda x:-eval_(x,e,be,target),[(.1,1.),(.3,1.5),(.005,.14),(-18,-7),(.08,.95)],maxiter=130,tol=.0001,seed=3)
  print(e,rr.x,eval_(rr.x,e,be,target,True),flush=True)
