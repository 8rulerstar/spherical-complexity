import numpy as np
from pathlib import Path
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr
from scipy.special import roots_legendre
from math import sqrt,exp,pi
P=Path(__file__).absolute().parent
def phi(x):return np.exp(-np.asarray(x)**2/2)/sqrt(2*pi)
def mills(t):
 r=phi(t)/ndtr(t);return t+r,1-r*(t+r),r
def trial(e,profile):
 m=2*e;d=2-m
 def pars(u):
  a=1+u*u/((1+u)*d);t=brentq(lambda t:mills(t)[0]-m*sqrt(a),0,3)
  return a,t,mills(t)[1]/a
 if profile=='ordinary':u=0
 else:u=brentq(lambda u:pars(u)[2]-d*(1+u),0,.998)
 a,t,v=pars(u);s=1/sqrt(a)
 xx,ww=roots_legendre(120);x=(xx+1)*6;w=6*ww*phi(x/s-t)/(ndtr(t)*s)
 def value(q):
  c=sqrt(q*(1-q));delta=(1-q)/2
  z=brentq(lambda z:w@ndtr((z-q*x)/c)-delta,-15,8)
  k=(z-q*x)/c
  gain=-e*(1-q)**2-2*w@(q*x*ndtr(k)-c*phi(k))
  return gain
 qs=np.linspace(.001,.9999,300);vs=[value(q) for q in qs]
 ii=max(range(len(qs)),key=lambda i:vs[i]);opt=minimize_scalar(lambda q:-value(q),bounds=(qs[max(ii-1,0)],qs[min(ii+1,len(qs)-1)]),method='bounded')
 return (e,profile,a,t,opt.x,e-opt.fun,-opt.fun)
if __name__=='__main__':
 import csv
 with (P/'trial.csv').open('w') as ff:
  out=csv.writer(ff);out.writerow(['e','profile','half_gauss_precision','shape','q','conditional_lower','gain_above_tag'])
  for e in [.74,.75,.7522,.754,.755,.756,.757,.758,.759,.76,.761,.762,.763,.76317]:
   for p in ['ordinary','spectral']:
    row=trial(e,p);out.writerow(row);print(*row)
