"""Separate direct quadratures for row, entropy, and decoding bounds."""
import csv
from pathlib import Path
import mpmath as mp
mp.mp.dps=42
f=mp.mpf
here=Path(__file__).absolute().parent
norm=lambda x: mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
def integral(fun,a,b):return mp.quad(fun,[a,b])
def H(x):return mp.log(1/(x**x*(1-x)**(1-x)))
def rel(x,y):return mp.log(x**x*(1-x)**(1-x)/(y**x*(1-y)**(1-x)))
def spectral_f(u):return (mp.log(1+u)-u+u*u/2)/2
def assess(row,T):
    e,beta,a,b,theta,p,eta,z,u,l=[f(row[k]) for k in (
        'energy','beta','low_field','high_field','eligible','flip_prob','bias_split',
        'row_threshold','angular_u','angular_linear')]
    k=theta*z*z+2*integral(lambda x:(x*x-z*z)*norm(x),z,mp.inf)+f('.0001')
    d=f('.0001');r=f('.01');s=2*mp.sqrt(H(d)+d*mp.log(1+2/r))+f('.0001')
    rect=(mp.sqrt(k)+s)**2/(1-r)**2
    drift=rect*theta*(4*p/(eta*a))**2
    fluct=theta*f('1.0001')/k*integral(norm,(1-eta)*a/(4*mp.sqrt(p*(1-p)*k)),mp.inf)
    credit=theta*(H(p)-2*beta*p*(b+f('2.001')*p))-H(drift+fluct)
    m=2*e;dc=2-m;g=-u*u/(2*(1+u)*dc)
    tilted=lambda x: norm(x)*mp.exp(l*x+g*x*x)
    mass=integral(tilted,0,mp.inf)
    moderate=integral(tilted,a,b)/mass
    rare=(mp.log(2*mass)+m*m/4-l*m-g*(m*m+dc*(1+u))-spectral_f(u)
         -rel(theta,moderate))
    rawtilt=lambda x:norm(x)*mp.exp(f('1.35')*x)
    raw=mp.log(2*integral(rawtilt,0,mp.inf))+m*m/4-f('1.35')*m
    rare=max(rare,raw-spectral_f(1))
    allowed=integral(rawtilt,a,b)/integral(rawtilt,0,mp.inf)
    rare=min(rare,raw-rel(theta,allowed))
    value=max(rare,T-credit)
    assert f(row['rejected_estimator_cutoff'])<value<f(row['certified_upper'])
    print('independent real quadrature',e,'credit',mp.nstr(credit,18),'upper',mp.nstr(value,20))
if __name__=='__main__':
    therm={}
    for name in ('thermal-refine.log','deep-thermal.log'):
        for line in (here/name).read_text().splitlines():
            en,den,_,_,lo,hi=line.split()
            if int(den) in (900,1100):therm[en]=f(hi)+f('1e-16')
    for row in csv.DictReader((here/'bounds.csv').open()):
        assess(row,therm[row['energy']])
