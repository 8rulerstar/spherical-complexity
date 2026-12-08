"""Directed saddle and quartet checks on both replicas of the tagged family."""
from math import comb
from pathlib import Path
from flint import arb as Ball, ctx
import mpmath as mp
import csv

ctx.prec=200
mp.mp.dps=76
here=Path(__file__).parent
DEPTHS=('.675','.68','.69','.70','.72')

def saddle(e):
    def residual(t,m,pdf,cdf):
        d=2-m
        mills=pdf(t)/cdf(t)
        mean=t+mills
        alpha=(mean/m)**2
        v=(1-mean*mills)/alpha
        u=v/d-1
        return (alpha-1)*d*(1+u)-u**2,alpha,v,u,mills
    def ball(t):
        return residual(t,2*Ball(e),
                        lambda x:(-x*x/2).exp()/(2*Ball.pi()).sqrt(),
                        lambda x:(-x/Ball(2).sqrt()).erfc()/2)
    def scout(t):
        return residual(t,2*mp.mpf(e),mp.npdf,mp.ncdf)[0]
    near=mp.findroot(scout,(1,1.45))
    # This is a bisection bracket of an interior stationary root; convexity
    # of the scalar minimization establishes uniqueness on the selected branch.
    lo=Ball(mp.nstr(near-mp.mpf('1e-43'),65))
    hi=Ball(mp.nstr(near+mp.mpf('1e-43'),65))
    assert ball(lo)[0]<0<ball(hi)[0]
    t=lo.union(hi)
    _,alpha,v,u,mills=ball(t)
    m=2*Ball(e)
    assert alpha>1 and 0<u<1 and v>2-m
    return m,t,alpha,v,u,mills


def central_moments(m,t,alpha):
    ac=alpha.sqrt()
    raw=[Ball(1),m]
    for k in range(2,5):
        raw.append(t/ac*raw[-1]+(k-1)/alpha*raw[-2])
    return [sum(comb(k,i)*(-m)**(k-i)*raw[i] for i in range(k+1)) for k in range(5)]


def row_quartic(m,mu):
    v=mu[2]
    a=(2-m)/v
    b=a*a
    # H=a*x+(a+b*x)*y; the one-body projection lives in span(x,x*x-v).
    def h(j):
        return sum(comb(j,l)*a**(j-l)*mu[l]*sum(
            comb(l,i)*a**(l-i)*b**i*mu[j-l+i] for i in range(l+1)
        ) for l in range(j+1))
    lin=a+v*a*b
    quad=(a*a+v*b*b)/2
    projected=lin*lin*v+2*lin*quad*mu[3]+quad*quad*(mu[4]-v*v)
    return projected-h(3)/6-(h(4)-3*h(2)**2)/24


def scalar_row(e):
    m,t,alpha,v,u,mills=saddle(e)
    d=2-m
    atom=u/(d+u)
    r=m-v/d
    assert -1<r<1
    moments=central_moments(m,t,alpha)
    assert (moments[2]-v).contains(0)
    gauss=[Ball(1),Ball(0),v,Ball(0),3*v*v]
    coefficient=Ball(1)/6+row_quartic(m,gauss)-row_quartic(m,moments)
    assert coefficient>0 and atom>0
    s_cost=(1+r*r)/4-d.log()/2
    raw_cost=m*m/4+(v-1-v.log())/2
    f=((1+u).log()-u+u*u/2)/2
    assert (s_cost-raw_cost-f).contains(0)
    return [m,t,alpha,v,u,r,atom,coefficient]

if __name__=='__main__':
    assert __debug__
    results=[scalar_row(e) for e in DEPTHS]
    # The stricter comparison uses the very same directed expression.
    def clears(e,threshold):
        return scalar_row(e)[-1]>Ball(threshold)
    assert clears('.675','.029') and not clears('.675','.06') and results[0][-1]<Ball('.06')
    print('strengthened .675 quartic threshold .06 rejected by',results[0][-1])
    with (here/'saddles.csv').open('w') as output:
        writer=csv.writer(output)
        names=['m','t','precision','variance','u','r','atom','quartic']
        writer.writerow(['depth']+[p+'_'+s for p in names for s in ('lower','upper')])
        for e,row in zip(DEPTHS,results):
            # Record rational outward decimal endpoints, checked with Arb.
            end=[]
            for val in row:
                center=mp.mpf(val.mid().str(35,radius=False))
                unit=mp.mpf('1e-27')
                l,h=(mp.nstr(z,65) for z in (mp.floor(center/unit)*unit-unit, mp.ceil(center/unit)*unit+unit))
                assert Ball(l)<val<Ball(h)
                end.extend([l,h])
            writer.writerow([e]+end)
            print(e,'v',row[3],'upper-edge mass',row[6],'quartic',row[-1])
