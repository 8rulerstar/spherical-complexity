"""Symmetric quantitative check independent of the interval moment recurrence."""
from math import exp,sqrt,pi,log
from scipy.optimize import brentq
from scipy.special import ndtr
from quadrature import direct
def axis(e):
    def mills(t):return exp(-t*t/2)/(sqrt(2*pi)*ndtr(t))
    t=brentq(lambda t:t+mills(t)-2*e,.3,2,xtol=5e-15)
    return log(2*ndtr(t))+mills(t)**2/2-e**2
ec=.672132975880878
coeff=[]
for h in [.001,.0005,.00025]:
    # Below the boundary direct() still solves the equality-constrained saddle.
    raw=sum(axis(x)-direct(x) for x in (ec+h,ec-h))/(2*h*h)
    coeff.append(raw)
    print(f'{h:.8f} {raw:.12f}')
rich=(4*coeff[-1]-coeff[-2])/3
print(f'symmetric extrapolation {rich:.12f}')
assert abs(rich-5.94466495245)<1e-6
