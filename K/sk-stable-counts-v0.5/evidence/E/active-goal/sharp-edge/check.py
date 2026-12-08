"""Check the cubic spectral mass scale and evaluate the row coefficient by half-line moments."""
from math import cos, exp, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from flint import arb, ctx

ctx.prec=180
for size in ('.1','.01','.001'):
    t=arb(size)
    a=(t+t.sin())/arb.pi()
    b=(t-(2*t).sin()/2)/arb.pi()
    ratio=b/a**3
    assert arb('.8') < ratio < arb('.84')
    # The proposed quadratic coercivity with constant 1/4 is false for this actual band.
    assert not b >= a*a/4
    width=2*(1-cos(float(size)))
    # x=2-y²; avoid subtracting nearly equal numbers within the integral.
    a2=quad(lambda y: sqrt(4-y*y)/pi,0,sqrt(width))[0]
    b2=quad(lambda y: y*y*sqrt(4-y*y)/pi,0,sqrt(width))[0]
    assert abs(float(ratio.mid())-b2/a2**3)<2e-10
    print('angle',size,'B/a³',ratio,'mutant B >= a²/4 rejected')

def moments(t):
    def moment(k):
        return quad(lambda h: h**k*exp(-.5*h*h+t*h),0,float('inf'),
                    epsabs=2e-13,epsrel=2e-13)[0]
    z=moment(0)
    m=moment(1)/z
    v=moment(2)/z-m*m
    third=moment(3)/z-3*m*v-m**3
    return m,v,third

def critical(t):
    m,v,_=moments(t)
    return m+v-2

t=brentq(critical,.2,1.8,xtol=2e-15)
m,v,third=moments(t)
coefficient=(2*(1+third/v)/v)**3/6
assert abs(m/2-.6721329758808779)<1e-13
assert abs(coefficient-14.40609703287439)<2e-11
print('half-line moment quadrature: e_c',m/2,'coefficient',coefficient)
