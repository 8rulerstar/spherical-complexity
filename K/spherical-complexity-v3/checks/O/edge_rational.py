"""Independent rational inequalities for the band argument. Uses no interval library."""
from fractions import Fraction as F
from math import isqrt

def sqrt_bounds(x):
    scale=10**38
    lo=isqrt(x.numerator*scale**2//x.denominator)
    return F(lo,scale), F(lo+1,scale)

s=F(9,16)
b=F(3,10)
B=F(52,5)
d0=2*(1-b)
A=F(16,5)
g_lo,g_hi=sqrt_bounds(d0/4)
# Direct free bulk slope from the joint radial/component Gaussian equations in N.
k_lo,k_hi=sqrt_bounds(d0)
V=A+B-A*A
Slo=k_lo*(A+B)/(2*B-V)
Shi=k_hi*(A+B)/(2*B-V)
Etlo=(2-s)/Shi
Ethi=(2-s)/Slo
Rlo=Etlo-g_hi*(2+s)
Rhi=Ethi-g_lo*(2+s)
coeff=lambda r,S:r*r*(S/(s*s))**6/(2*b)
assert F('1.80351099841409')<coeff(Rlo,Slo)<coeff(Rhi,Shi)<F('1.80351099841410')

E=F('1.63')
lo,hi=F('1.49'),F('1.50')
beta=F(7,9)
field_mass=F(7,100)
expected=field_mass**3*(E-g_hi*(4-lo))
assert expected>F('0.000049')
band=F(1,10**9)
cap=F(1,10**5)
# log(25)<4 and sqrt(1e-9)<.000032.
assert cap*cap/(8*b)>24*band*F('.000032')
# For every a in the interval: Q >= 0.70 * bandwidth off-band.
assert (1-beta*(2-lo))**2/(2-lo)>F('.70')
assert 1-(2-lo)/(1-beta*(2-lo))>F('.15')
slope=F(2,10**11)
max_ratio=slope/(F('.70')*band)
dual_gain=slope*(1-field_mass-F('.85')/(1-max_ratio))/2
gain=F(4,10**13)
assert gain<dual_gain<F(1,10**12)
assert (expected-cap)**2/(2*b)>gain
# Use signed derivative brackets without evaluating any logarithms.
def derivative_signs(a):
    # Bulk derivative of F = E*g*(1/b-12/B) + a*(8g²/B-1/2-g²/b)
    z=(a-(2-s))/s
    affine=a*(8*d0/(4*B)-F(1,2)-d0/(4*b))-z*z/(2*s*(1-z))
    return [E*g*(1/b-12/B)+affine for g in (g_lo,g_hi)]
assert min(derivative_signs(F('1.4962')))>0
assert max(derivative_signs(F('1.4963')))<0
minimum_curvature=F(1,2)+d0/(4*b)-2*d0/B
assert minimum_curvature>1 and F('.0037')**2/2>gain
assert 6*E-4*g_lo*F('1.4962')<2*sqrt_bounds(B)[0]
print('Rational certificates: 1.80351099841409 < C6 < 1.80351099841410.')
print('Four separate checks at 1.63: mark outside, mass below .07, scalar residual, band net.')
print('The off-band dual gain exceeds 4e-13 and is below 1e-12 for these test parameters.')

E=F('1.558')
assert min(derivative_signs(F('1.4375530')))>0 and max(derivative_signs(F('1.4375532')))<0
assert 6*E-4*g_lo*F('1.4375530')<2*sqrt_bounds(B)[0]
l=F(1,10**22)
tau=F(2,10**15)
tt=F(4,10**28)
d=2-F('1.437548')
qlo=l*(1-beta*d)**2/d
alpha=1-d/(1-beta*d)
u=F(7,10**5)
mu=u**3*(E-g_hi*(2+d))
cost=tt*(1-u-(1-alpha)/(1-tt/qlo))/2
assert F(1,10**32)<cost<F(2,10**32)
assert mu>tau and (mu-tau)**2/(2*b)>F(1,10**32)
assert tau*tau/(8*b)>24*l/F(10**11)
assert F('.000005')**2/2>F(1,10**32)
print('At 1.558 the clipping, mass, mark and net tests independently give gap >1e-32.')

E=F('1.63')
ell=F(4,10**6)
cap=F(29,10**5)
lam=F(2,10**6)
d=2-F('1.4959')
m0=F('.14')
cq=F('.70')
assert 1-d/(1-beta*d)>F('.17') and (1-beta*d)**2/d>cq
r=lam/(cq*ell)
# pi>3.14; log(25)<3.22 since sum_{i=0}^{14} 3.22^i/i!>25.
from math import factorial
assert sum(F('3.22')**i/factorial(i) for i in range(15))>25
pi_low=F('3.14')
ellroot=F('.002')
assert ellroot**2==ell
rem=lam**2/((1-r)*pi_low*cq*cq*ellroot)
ang=(lam*(F('.17')-m0)-rem)/2
net=cap**2/(8*b)-6*F('3.22')*2*ell*ellroot/(3*pi_low)
mu=m0**3*(E-g_hi*(2+d))
assert mu>cap and net>0
assert F(2,10**8)<ang<F(3,10**8) and (mu-cap)**2/(2*b)>F(2,10**8)
assert minimum_curvature*F('.0003')**2/2>F(2,10**8)
print('Independently enclosed integrated-log, residual and scalar-mark decrements >2e-8 at 1.63.')
