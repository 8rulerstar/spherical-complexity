"""Direct semicircle quadratures with radial-coordinate optimization (SciPy)."""
import math
from functools import lru_cache
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

p,c = 6,.7
g = math.sqrt(c/2)
h = (p-2)*g
A,B = 2*c+p*(1-c),2*c+p*(p-1)*(1-c)
s = p*(1-c)/A
edge = 2*math.sqrt(B)
origin = .5*(1+math.log(B/A))

def sc(f):
    return quad(lambda t:2*math.sin(t)**2/math.pi*f(t),0,math.pi,epsabs=2e-13,epsrel=2e-13)[0]

@lru_cache(None)
def potential(x):
    assert x>1.9999999999998
    return sc(lambda t:math.log(max(0.,x-2)+4*math.sin(t/2)**2))

def tilt(allowed):
    if allowed<=0:
        return math.inf
    def mean(lam):
        return sc(lambda t:s/(4*math.sin(t/2)**2+2*s*lam))
    if mean(0)<=allowed:
        return 0.
    return brentq(lambda lam:mean(lam)-allowed,0,max(1.,1/allowed),xtol=1e-15)

def objective(e,r,gate):
    a=(p*e-r)/h
    val=origin+potential(r/math.sqrt(B))-a*a/4-(e-g*a)**2/(2*(1-c))
    if not gate:
        return val
    allowed=2-a
    lam=tilt(allowed)
    if lam==math.inf:
        return -math.inf
    return val+lam*allowed-sc(lambda t:.5*math.log1p(2*s*lam/(4*math.sin(t/2)**2)))

def optimum(e,gate):
    fun=lambda r:-objective(e,r,gate)
    res=minimize_scalar(fun,method='bounded',bounds=(edge,edge+4.),options={'xatol':1e-14})
    return max(-res.fun,objective(e,edge,gate))

def contact_face(e,gate):
    a=(p*e-edge)/h
    # f_r(e,edge+), including the derivative of the supremum over the tilt.
    edge_slope=sc(lambda t:1/(4*math.sin(t/2)**2))/math.sqrt(B)
    return (edge_slope+a/(2*h)-g*(e-g*a)/(h*(1-c))+
            (tilt(2-a)/h if gate else 0.))

def radial(r):
    # Optimize the pure-p contribution at fixed r via direct numerical optimization.
    best=minimize_scalar(lambda e:-objective(e,r,False),bounds=(.7,2.4),method='bounded')
    return best.x,-best.fun

def check(label,result,directed):
    assert abs(result-directed)<1e-10,(label,result,directed)
    print(label,format(result,'.15f'))

a_limit=2-sc(lambda t:s/(4*math.sin(t/2)**2))
onset=brentq(lambda e:(p*e-edge)/h-a_limit,1.63,1.65)
check('onset',onset,1.641925345653519824)
for gate,zero,detach in ((False,1.68966371828587147,1.68997325877796522),
                         (True,1.68728737373089431,1.67772623563594274)):
    check('zero gate='+str(gate),brentq(lambda e:optimum(e,gate),1.68,1.70,xtol=1e-14),zero)
    check('face exit gate='+str(gate),brentq(lambda e:contact_face(e,gate),1.66,1.70),detach)
radstart,_=radial(edge)
radend,_=radial(brentq(lambda r:radial(r)[1],edge+.01,edge+.4))
check('radial start',radstart,1.517601458503256405)
check('radial end',radend,1.579700255778618889)
for e,expected in ((1.56,.02107915276041694),(1.57,.01056641595564011),
                   (1.60,-.02318333143837403),(1.63,-.05983423291588879),
                   (1.66,-.09904973409668727)):
    r=brentq(lambda x:radial(x)[0]-e,edge,edge+1.3)
    check('radial rate '+str(e),radial(r)[1],expected)
