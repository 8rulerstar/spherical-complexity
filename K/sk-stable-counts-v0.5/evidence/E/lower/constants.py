"""[구간산술 인증] Curvature and margin slopes by directed normal integration."""
import sys
sys.dont_write_bytecode = True
from decimal import Decimal as D
from pathlib import Path
sys.path.insert(0, str(Path(__file__).absolute().parent.parent / 'field'))
from interval_normal import Interval as I, _density, _normal_cdf

def terms(t):
    s = _density(t) / _normal_cdf(t)
    m = t + s
    return s, m, 1 - s*m

def root(fn, lo, hi):
    lo, hi = D(lo), D(hi)
    assert fn(I.point(lo)).upper < 0 < fn(I.point(hi)).lower
    for _ in range(80):
        mid = (lo+hi)/2
        x = fn(I.point(mid))
        if x.upper < 0:
            lo = mid
        elif x.lower > 0:
            hi = mid
        else:
            raise ArithmeticError('Unseparated root sign')
    return I(lo,hi)

def emit(label, value):
    print('[구간산술 인증]',label,'[',value.lower,',',value.upper,']')

def compare(label, value, small, large):
    for cut in (D(small),D(large)):
        result = 'PASS' if value.lower > cut else ('FAIL' if value.upper < cut else 'INDETERMINATE')
        print('[구간산술 인증]',label,'>',cut,result)
        assert result == ('PASS' if cut == D(small) else 'FAIL')

def main():
    t=root(lambda t: terms(t)[1]+terms(t)[2]-2,'1','1.2')
    s,m,v=terms(t)
    M2=t*m+1
    M3=t*M2+2*m
    M4=t*M3+3*M2
    R=M4-M2.square()-(M3-m*M2).square()/v
    L=2+2*s*(m.square()-v)/v
    A=L.square()/(2*R)
    for name,val in [('depth',m/2),('residual variance',R),('slope of the variance excess',L),('quadratic entropy coefficient',A)]:
        emit(name,val)
    tick=(A.lower*100).to_integral_value(rounding='ROUND_FLOOR')/100
    compare('quadratic coefficient',A,tick,tick+D('.01'))
    for depth in ('.69','.70'):
        e=I.point(depth)
        ts=root(lambda t: terms(t)[2]-(2-2*e),'.5','1.5')
        gap_density,affine,_=terms(ts)
        emit(depth+' base margin',2*e-affine)
        emit(depth+' gain slope in decreasing margin',gap_density)
        tick=(gap_density.lower*10000).to_integral_value(rounding='ROUND_FLOOR')/10000
        compare(depth+' slope',gap_density,tick,tick+D('.0001'))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
