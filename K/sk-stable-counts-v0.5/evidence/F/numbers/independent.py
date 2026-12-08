"""Physical-coordinate moment solve, row entropy integral, and edge log resolvent integral."""
import csv
from pathlib import Path

import mpmath as mp

mp.mp.dps=62
HERE=Path(__file__).absolute().parent


def raw(p,a):
    # Integration by parts for the unnormalized kernel exp(p*x-a*x*x/2), x>0.
    z=mp.sqrt(mp.pi/(2*a))*mp.exp(p*p/(2*a))*mp.erfc(-p/mp.sqrt(2*a))
    moment1=(p*z+1)/a
    moment2=(z+p*moment1)/a
    return moment1/z,moment2/z


def integral_rate(p,a,e):
    """Recover row entropy and variance by direct positive-half-line quadrature."""
    def kern(x):
        return mp.exp(p*x-a*x*x/2)
    grid=(0,1,3,7,mp.inf)
    z=mp.quad(kern,grid)
    mean=mp.quad(lambda x:x*kern(x),grid)/z
    var=mp.quad(lambda x:(x-mean)**2*kern(x),grid)/z
    # Integrate -density log density without taking a logarithm near underflow.
    entropy=mp.log(z)+mp.quad(lambda x:(a*x*x/2-p*x)*kern(x),grid)/z
    assert abs(mean-2*e)<mp.mpf('1e-53')
    return mp.log(2)-mp.log(2*mp.pi)/2+entropy-var/2-e**2, var


def spectral_cost(y,ratio):
    # Eigenvalue lambda=2cos(phi); d(sc)=2 sin²(phi)/pi dphi.
    def edge(phi):
        if not phi:
            return 0
        gap=4*mp.sin(phi/2)**2
        return (2/mp.pi)*mp.sin(phi)**2*mp.log1p(y/gap)
    return (mp.quad(edge,[0,mp.sqrt(y),1,mp.pi])-mp.log1p(y*ratio))/2


def solve(e):
    m=2*e
    k=2-m
    p0=mp.findroot(lambda p:raw(p,1)[0]-m,(1,mp.mpf('1.5')))
    _,sq0=raw(p0,1)
    z0=(sq0-m*m)/k-1
    y0=z0*z0/(1-z0)
    def stationary(p,a,y):
        first,second=raw(p,a)
        v=second-first**2
        # m_sc(2+y)=(2+y−sqrt(y(4+y)))/2 calculated without subtraction.
        msc=2/(2+y+mp.sqrt(y*(4+y)))
        return first-m, a-1-y*k/(v*(v+y*k)), msc-k/(v+y*k)
    p,a,y=mp.findroot(stationary,(p0,1,y0),tol=mp.mpf('1e-58'),maxsteps=80)
    assert p>0 and a>1 and y>0
    j,v=integral_rate(p,a,e)
    uvalue=j-spectral_cost(y,k/v)
    def cap(p,a):
        first,second=raw(p,a)
        return first-m,second-first**2-k
    pc,ac=mp.findroot(cap,(p,a),tol=mp.mpf('1e-58'),maxsteps=60)
    lower,vc=integral_rate(pc,ac,e)
    assert abs(vc-k)<mp.mpf('1e-52')
    return uvalue,lower,uvalue-lower


def main():
    assert __debug__
    with (HERE/'bounds.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==5
    for r in rows:
        result=solve(mp.mpf(r['e']))
        for val,name in zip(result,('U','Jcap','U_minus_Jcap')):
            assert mp.mpf(r[name+'_lo'])<val<mp.mpf(r[name+'_hi']),(r['e'],name,val)
        print(r['e'],*(mp.nstr(v,41) for v in result),flush=True)
    print('independent half-line and semicircle quadratures lie in all 15 directed boxes')


if __name__=='__main__':
    main()
