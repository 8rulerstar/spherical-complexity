"""Directed constants for an atom spread across an upper semicircle band."""
from math import comb
from flint import arb as A, ctx
ctx.prec = 220

def bisect(f, lo, hi, steps=150):
    lo, hi = A(lo), A(hi)
    assert f(lo)<0<f(hi)
    for _ in range(steps):
        mid = (lo+hi)/2
        value = f(mid)
        if value<0:
            lo=mid
        elif value>0:
            hi=mid
        else:
            break
    return lo.union(hi)

def phi(t): return (-t*t/2).exp()/(2*A.pi()).sqrt()
def Phi(t): return (-t/A(2).sqrt()).erfc()/2
def critical(t):
    mills=phi(t)/Phi(t)
    return (t+mills)*(1-mills)-1

def quartic(mu,v):
    # In centered critical coordinates B=X+Y+XY, psi=(1+v)X+(1+v)(X²−v)/2.
    def moment(j):
        value=A(0)
        for i in range(j+1):
            for k in range(i+1):
                value+=comb(j,i)*comb(i,k)*mu[j-i+k]*mu[i]
        return value
    variance=(1+v)**2*(v+mu[3]+(mu[4]-v*v)/4)
    return variance-moment(3)/6-(moment(4)-3*moment(2)**2)/24

def calculate():
    t=bisect(critical,'1.08','1.10')
    m=t+phi(t)/Phi(t); v=2-m
    raw=[A(1),m]
    for j in range(2,5):
        raw.append(t*raw[-1]+(j-1)*raw[-2])
    mu=[sum(comb(j,i)*(-m)**(j-i)*raw[i] for i in range(j+1)) for j in range(5)]
    assert mu[1].contains(0) and mu[2].overlaps(v)
    mu[1],mu[2]=A(0),v
    C=A(1)/6+quartic([A(1),A(0),v,A(0),3*v*v],v)-quartic(mu,v)
    assert C>A('.02946791780432') and C<A('.02946791780435')
    y=bisect(lambda y: y+2*(1-y)*(-y).log1p(),'.70','.73')
    ratio=y*y/(-(-y).log1p())
    K=(3*A.pi()*C*ratio)**(A(2)/3)
    beta=A(8)/11
    passed=3*v*K/10
    failed=v*K*(1-beta)*beta**(A(8)/3)/2
    dp=2*(1+mu[3]/v)/v**2
    return dict(C=C, t=y.sqrt(), K=K, limit_upper_p=passed, method_floor_p=failed,
                p_slope=dp, limit_upper_delta=passed*dp**(A(11)/3),
                method_floor_delta=failed*dp**(A(11)/3))

if __name__=='__main__':
    vals=calculate()
    for key,val in vals.items():
        print(key,val.str(26))
    def passes_band_test(K):
        y=vals['t']**2
        return A(K)**(A(3)/2)*(-(-y).log1p())/(3*A.pi())-vals['C']*y**2
    assert passes_band_test('.24')>0 and passes_band_test('.23')<0
    print('K=.24 passes the band-hump test; K=.23 fails at the same interior q/p',vals['t'].str(12))
