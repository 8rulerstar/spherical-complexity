"""A uniform finite-band decrement for the scalar SK upper on a closed depth interval."""
from fractions import Fraction as F
from flint import arb as A, acb, ctx
from scipy.optimize import brentq
from scipy.special import ndtr
import numpy as np

ctx.prec = 110
b = A('.005')
c0 = A('.11867')
pi = A.pi()
target = A('.00018')


def point(x):
    return A(x.numerator) / x.denominator


def segment(lo, hi):
    return point(lo).union(point(hi))


def cdf(x):
    return (-x/A(2).sqrt()).erfc()/2


def free(t):
    mills = (-t*t/2).exp()/((2*pi).sqrt()*cdf(t))
    return t+mills, 1-mills*(t+mills)


def numerical_shape(mean):
    def gauss(t):
        r = np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t)
        return t+r, 1-r*(t+r)
    d = 2-mean
    def res(u):
        a = 1+u*u/((1+u)*d)
        t = brentq(lambda z: gauss(z)[0]-mean*np.sqrt(a), .1, 3)
        return d*(1+u)-gauss(t)[1]/a
    return brentq(res, 0, .8)


def invert_mean(value):
    l, h = [], []
    for end in (value.lower(), value.upper()):
        y = float(end)
        def residual(t):
            return t+np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t)-y
        center = brentq(residual, 0, 3)
        l.append(A(str(center-1e-12)))
        h.append(A(str(center+1e-12)))
    assert free(l[0])[0] < value.lower() and free(h[1])[0] > value.upper()
    return l[0].union(h[1])


def saddle(energy):
    m, d = 2*energy, 2-2*energy
    def fields(u):
        a = 1+u*u/((1+u)*d)
        t = invert_mean(m*a.sqrt())
        # The unit-precision variance at location t is increasing on t>1:
        # its derivative is mills*((t+mills)*(t+2*mills)-1).
        assert t > 1
        v = free(t.lower())[1].union(free(t.upper())[1])/a
        return a,t,v
    mu = float(m.mid())
    uhat = numerical_shape(mu)
    width = .00005
    while True:
        left, right = A(str(uhat-width)), A(str(uhat+width))
        if d*(1+left)<fields(left)[2] and d*(1+right)>fields(right)[2]: break
        width *= 2
        assert width<.1
    u = left.union(right)
    a,t,v = fields(u)
    return m,d,t,a,v


def positive(x):
    return max(A(0), x.lower())


def certified_gain(params,v,p,h,threshold):
    m,d,t,a,vstar = params
    # All boxes are in the strictly positive-r branch required by the band mass estimate.
    r = m-v/d
    assert r>0 and r<1 and v>d and v<2*d
    ds = max(A(0),(v-vstar).lower(),(vstar-v).lower())
    xmin = min((v/d).lower(), (vstar/d).lower())
    vg = positive((1-1/(xmin*xmin))*(ds/d)**2/4)
    cap = d/(1-r)**2
    pv = 1-d/(1-r)
    reg = d*b.sqrt()*(4-b).sqrt()/(((1-r)**2+r*b)*pi)
    theta = b/cap
    # The entropy test rho=1 is interpreted by continuity from below.
    penalty = b*b.sqrt()*A(2)/3*(1+2*A(2).log())/pi
    sg = positive((theta*(pv+reg-p)+theta**2*(1-p)**2/2-penalty)/2)
    if vg+sg > threshold or p<=0: return vg+sg
    root = p.sqrt()
    sc = root*h/v
    residual = (1-p*(1+h*h/v)).max(0)
    mean = root*(1-h*m/v)+sc*t/a.sqrt()
    cov = sc/a
    var = residual+sc*sc/a
    fourier = (-2*var).exp()*(acb(0,2*mean).exp()*cdf(acb(t,2*cov*a.sqrt()))).real/cdf(t)
    rg = positive(c0-fourier)**2/2
    return vg+sg+rg


def cover(elo,ehi):
    params = saddle(segment(elo,ehi))
    m,d,t,a,vstar = params
    bounds = [(F('.62'),F('.705')),(F(0),F(1))]
    shift = F('.005')
    low,high = 2-2*ehi-shift,2-2*elo
    bands = [segment(low+(high-low)*i/8,low+(high-low)*(i+1)/8) for i in range(8)]
    # The supporting-line gap is monotone on either side of the saddle.
    for v0 in (point(bounds[0][0]),point(bounds[0][1])):
        ds = positive(abs(v0-vstar))
        xmin = min((v0/d).lower(), (vstar/d).lower())
        assert (1-1/(xmin*xmin))*(ds/d)**2/4 > target
    stack = [bounds]
    leaves = nodes = 0
    vol = F(0)
    while stack:
        box = stack.pop()
        v,p = [segment(*i) for i in box]
        nodes += 1
        if all(p*(1+h*h/v)>1 or certified_gain(params,v,p,h,target)>target for h in bands):
            leaves+=1
            vol+=(box[0][1]-box[0][0])*(box[1][1]-box[1][0])
            continue
        j = max(range(2),key=lambda k:(2 if k==0 else 1)*(box[k][1]-box[k][0]))
        l,r = box[j]
        assert r-l>F(1,1<<34), (elo,ehi,box,[certified_gain(params,v,p,h,target) for h in bands])
        mid=(l+r)/2
        for ends in [(l,mid),(mid,r)]:
            child=box.copy(); child[j]=ends; stack.append(child)
    assert nodes==2*leaves-1 and vol==F('.085')
    print('depth slab',elo,ehi,'leaves',leaves,'area',vol,flush=True)
    return leaves


if __name__=='__main__':
    left,right=F('.755'),F('.758')
    cuts=24
    total=0
    for j in range(cuts):
        l,r=[left+(right-left)*i/cuts for i in (j,j+1)]
        total+=cover(l,r)
    witness=certified_gain(saddle(point(left)),A('.653'),A('.335'),A('.49'),A('.0005'))
    assert witness<A('.0005')
    assert total==8487
    print('shifted .0005 lower comparison fails on same evaluator',witness)
    print('complete',cuts,'slabs, leaves',total,'decrement',target,flush=True)
