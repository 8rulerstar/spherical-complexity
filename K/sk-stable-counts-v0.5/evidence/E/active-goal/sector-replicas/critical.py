"""Projected third Hermite moment in critical units and independent positive-row integral."""
from flint import arb as R,ctx
from scipy.integrate import quad
from scipy.optimize import brentq
from math import exp
ctx.prec=160

def phi(x):return (-x*x/2).exp()/(2*R.pi()).sqrt()
def point(t):
    ell=phi(t)/((-t/R(2).sqrt()).erfc()/2)
    m=t+ell;v=1-m*ell
    return m,v,ell*(m*m-v)

def residual(t):
    m,v,_=point(t);return m+v-2
lo,hi=R('1.08816'),R('1.08818')
assert residual(lo)<0<residual(hi)
for j in range(115):
    mid=(lo+hi)/2
    if residual(mid)<0:lo=mid
    elif residual(mid)>0:hi=mid
    else:break
m,v,third=point(lo.union(hi));k=third-2
co=k*k/6
print('signed third Hermite coefficient',k,'pair q minus p / p³, lower coefficient',co)

def physical(t):
    def integral(j):return quad(lambda h:h**j*exp(t*h-h*h/2),0,25,epsabs=3e-13)[0]
    z=integral(0);m=integral(1)/z
    var=quad(lambda h:(h-m)**2*exp(t*h-h*h/2)/z,0,25,epsabs=3e-13)[0]
    return m,var,z
x=brentq(lambda t:sum(physical(t)[:2])-2,1.,1.2,xtol=1e-15)
m0,v0,Z=physical(x)
y=quad(lambda h:((1+h-m0)**3-3*(1+v0)*(1+h-m0))*exp(x*h-h*h/2)/Z,0,25,epsabs=1e-13)[0]
assert abs(y-float(k))<2e-13 and abs(y*y/6-float(co))<2e-13
print('physical positive-row integration',y,y*y/6)
from decimal import Decimal,ROUND_FLOOR
floor=Decimal(str(float(co))).quantize(Decimal('.0001'),rounding=ROUND_FLOOR);higher=floor+Decimal('.0001')
assert co>R(str(floor)) and co<R(str(higher))
print('same lower coefficient accepts',floor,'and rejects',higher)
