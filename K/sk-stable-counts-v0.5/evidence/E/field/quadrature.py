"""Check the analytic enclosures independently by direct half-line integration."""
from pathlib import Path
import csv, math
from scipy.integrate import quad
from scipy.optimize import root
ROOT=Path(__file__).absolute().parent

def direct(e):
    m=2*e
    v=2-2*e
    def moments(tilt,precision):
        def integral(k):
            return quad(lambda x:x**k*math.exp(tilt*x-precision*x*x/2),0,math.inf,
                        epsabs=2e-13,epsrel=3e-14)[0]
        z=integral(0)
        return z,integral(1)/z,integral(2)/z
    def residual(x):
        _,mean,second=moments(x[0],math.exp(x[1]))
        return mean-m,second-(v+m*m)
    sol=root(residual,[2,.4],tol=1e-11)
    assert sol.success and max(abs(y) for y in residual(sol.x))<2e-11
    eta,loga=sol.x
    z,mean,second=moments(eta,math.exp(loga))
    entropy=math.log(z)-eta*mean+math.exp(loga)*second/2
    return math.log(2)-math.log(2*math.pi)/2+entropy-v/2-e*e
if __name__=='__main__':
    with (ROOT/'field-rates.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==14
    for row in rows:
        e=float(row['energy'])
        val=direct(e)
        assert abs(val-float(row['S_lo']))<3e-11
        print(f'{e:.5f} {val:.12f}')
