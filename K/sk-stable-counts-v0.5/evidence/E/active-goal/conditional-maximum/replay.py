"""Compute mixed truncated-normal moments from Gaussian boundary terms."""
from pathlib import Path
import csv
from math import sqrt
from scipy.integrate import quad
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
from trials import trial,phi
P=Path(__file__).absolute().parent
for row in csv.DictReader((P/'certificate.csv').open()):
 e=float(row['e']);q=float(row['q']);m=2*e;_,_,a,t,*_=trial(e,row['row_law'])
 c=float(row['fixed_c_if_applicable'] or sqrt(q*(1-q)))
 sigma=1/sqrt(a);mu=t*sigma
 size=sqrt(q*q/a+c*c);r=q*sigma/size;w=c/size
 alpha=-t;delta=(1-q)/2;ph=ndtr(t);v=(1-phi(t)/ph*(t+phi(t)/ph))/a
 # Integrate in normalized comparator Y; the other normal is integrated analytically.
 def cdf(b):
  return quad(lambda y:phi(y)*ndtr((r*y-alpha)/w),-12,b,epsabs=2e-15,epsrel=1e-13)[0]/ph
 b=brentq(lambda b:cdf(b)-delta,-8,4)
 boundary=phi(b)*ndtr((r*b-alpha)/w)
 ez=(phi(alpha)*ndtr((b-r*alpha)/w)-r*boundary)/ph
 ez2=-w*boundary/ph
 hf=mu*delta+sigma*ez
 tau=-2*(hf-m*delta)/sqrt(v)
 base=e-e*(1-q)**2-2*(q*hf+c*ez2)
 if row['condition']=='prefix':
  s=v/(2-m)-1;base-=s*s*tau*tau/(2*(1+s))
 assert float(row['outward_lo'])<base<float(row['outward_hi'])
 print(e,row['row_law'],row['condition'],'row maximum trial',base,'residual overlap',tau)
